"""One target from catalogue row to refitted ephemeris, with an explicit status."""

import json
import zlib
from pathlib import Path

import numpy as np

from . import fit, lightcurves, recover
from .timesys import bjd_to_btjd

MIN_DEPTH_P = 1e-3  # chi-square probability that all transits share one depth
MIN_LOO_SNR = 4.0  # signal left after removing the strongest transit

STATUSES = {
    "recovered": "signal found at a unique period, timing converged",
    "ambiguous_period": "signal found, but another period fits nearly as well",
    "phase_conflict": "a clearly stronger signal exists at another phase",
    "not_recovered": "no signal above the threshold inside the catalogue uncertainties",
    "weak_fit": "box search passed but the transit fit has SNR < 7",
    "inconsistent_signal": "one transit carries the signal, or the depths disagree",
    "not_converged": "chains did not meet the convergence criteria",
    "no_data": "no usable light curve",
    "error": "processing failed; see the message",
}


def row_seed(r):
    return {"t0": float(bjd_to_btjd(r.pl_tranmid)), "period": float(r.pl_orbper),
            "sig_t0": float(r.sig_t0), "sig_p": float(r.sig_p)}


def companions(r, table):
    """Other TOIs of the same star with a usable ephemeris."""
    o = table[(table.tid == r.tid) & (table.toi.astype(str) != str(r.toi))
              & (table.group != "unusable")]
    # the same signal listed twice must not mask itself
    o = o[(o.pl_orbper / r.pl_orbper - 1).abs() > 0.01]
    return [{**row_seed(q), "dur": float(q.pl_trandurh / 24)} for q in o.itertuples()]


def timing_converged(res):
    """True when tc and P have converged although a nuisance parameter has not.

    Grazing shapes leave the radius ratio and impact parameter strongly correlated, and those
    chains mix slowly. They hardly affect the timing, which is what is published.
    """
    return ("tau_timing" in res and res["steps"] > 50 * res["tau_timing"]
            and res["ess_timing"] > 1000 and res["rhat_timing"] < 1.01
            and res["rhat_max"] < 1.1 and 0.1 < res["acceptance"] < 0.8)


def judge(h, res):
    """Status of a fitted signal from its search and fit diagnostics."""
    if res["fit_snr"] < recover.MIN_SNR:
        return "weak_fit"
    if res["snr_without_strongest"] < MIN_LOO_SNR or (res["depth_p"] or 0) < MIN_DEPTH_P:
        return "inconsistent_signal"
    if h["delta_chi2_second"] < recover.MIN_DELTA_CHI2:
        return "ambiguous_period"
    return "recovered" if res["converged"] or timing_converged(res) else "not_converged"


def reassess(o):
    """Apply the current acceptance rules to a stored result, without refitting.

    Keeps results written by earlier runs consistent with the code: status, sector
    linearity and error inflation are recomputed from the stored diagnostics.
    """
    q = o.get("fit")
    if not q:
        return o
    if "period" not in q:  # rejected before sampling
        return {**o, "status": judge(o["search"], q)}
    lin = fit.rephase_chi2(q["sector_oc"])
    new = fit.error_inflation(lin)
    if np.isclose(new, q["error_inflation"], rtol=1e-9, atol=0):
        return {**o, "status": judge(o["search"], q)}  # same rules: keep every digit as stored
    f = new / q["error_inflation"]
    q |= {"linearity": lin, "error_inflation": new}
    for c in ("period_err", "t0_err", "sigma_t2030", "loss_ratio_new"):
        q[c] *= f
    q["cov_t0_period"] *= f**2
    return {**o, "status": judge(o["search"], q)}


def process(r, table, seed=None, sampler=True, max_steps=12000, last_sector=None):
    """r: row with catalogue columns; seed: optional replacement starting ephemeris.

    last_sector: ignore every later sector (used to rehearse the blind test).
    """
    seed = seed or row_seed(r)
    dur, depth = float(r.pl_trandurh / 24), float(r.pl_trandep * 1e-6)
    out = {"toi": str(r.toi), "tid": int(r.tid), "seed": seed}
    data, log = lightcurves.get(int(r.tid))
    out["sectors"] = {s: [v["author"], v["exptime"]] for s, v in log["sectors"].items()}
    out["failed_sectors"] = log["failed"]
    if last_sector is not None:
        keep = data["sector"] <= last_sector
        data = {k: v[keep] for k, v in data.items()}
        out["sectors"] = {s: v for s, v in out["sectors"].items() if int(s) <= last_sector}
    if len(data["time"]) == 0:
        return {**out, "status": "no_data"}
    others = companions(r, table)
    t, flat, sig, _ = recover.prepare(data, dur, others, depth)
    args = (seed["t0"], seed["period"], seed["sig_t0"], seed["sig_p"], dur)
    out["search"] = h = recover.search(t, flat, sig, *args)
    # same search on the inverted light curve: what noise alone can reach here
    out["snr_inverted"] = recover.search(t, 2 - flat, sig, *args)["snr"]
    if h["snr"] < recover.MIN_SNR:
        return {**out, "status": "not_recovered"}
    if h["snr_any_phase"] ** 2 - h["snr"] ** 2 > recover.MIN_DELTA_CHI2:
        return {**out, "status": "phase_conflict"}
    if not sampler:
        return {**out, "status": "searched"}
    rng = np.random.default_rng(zlib.crc32(str(r.toi).encode()))
    res, x, _, _ = fit.run(data, h, dur, depth, others, rng, screen=lambda c: judge(
        h, {**c, "converged": True}) == "recovered", max_steps=max_steps)
    out["fit"] = res
    out["status"] = judge(h, res)
    if x is not None:
        out["_samples"] = x[:: max(len(x) // 4000, 1)]
    return out


def safe_process(r, table, out_dir, seed=None, max_steps=12000, last_sector=None):
    """Run process, write <toi>.json (and thinned chains) and never raise."""
    out_dir = Path(out_dir)
    (out_dir / "chains").mkdir(parents=True, exist_ok=True)
    try:
        o = process(r, table, seed, max_steps=max_steps, last_sector=last_sector)
    except Exception as err:
        o = {"toi": str(r.toi), "tid": int(r.tid), "status": "error",
             "message": f"{type(err).__name__}: {err}"[:500]}
    x = o.pop("_samples", None)
    if x is not None:
        np.savez_compressed(out_dir / "chains" / f"{o['toi']}.npz", samples=x.astype(np.float64))
    (out_dir / f"{o['toi']}.json").write_text(json.dumps(o, indent=1))
    return o
