"""Blind test: are the transits of new TESS sectors where the published ephemerides put them?

The rules are in blindtest/PROTOCOL.md and were published before the data. In short, for every
object and every new sector: find the strongest box-shaped dip at any phase of the orbit, using
the frozen period and duration, and compare its phase with the prediction. The prediction plays
no part in choosing the dip, so a wrong ephemeris cannot confirm itself.
"""

import json
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import beta

from . import fit, lightcurves, recover, vet
from .batch import FITS, SAFETY, job_rows, load_tables
from .process import companions, safe_process
from .timesys import bjd_to_btjd, btjd_to_bjd

FIRST_SECTOR, LAST_SECTOR = 110, 121
MIN_EXPECTED_SNR = 8.0  # a sector where the transit should be weaker than this decides nothing
MIN_SNR = 5.0  # needed at the predicted phase
MIN_DELTA_CHI2 = recover.MIN_DELTA_CHI2  # a dip elsewhere wins only by this margin

SHAPE = ("rp_rs", "impact", "log_duration_d", "q1", "q2")
OUT = Path("blindtest")


def prediction(r, q, chain):
    """One line of the frozen table. r: TOI row; q: accepted fit; chain: posterior samples."""
    p = np.median(chain, axis=0)
    dur = min(float(r.pl_trandurh), q["duration_h"])
    return {"toi": str(r.toi), "tid": int(r.tid), "period": q["period"],
            "period_err": q["period_err"], "t0_bjd": q["t0_bjd"], "t0_err": q["t0_err"],
            "cov_t0_period": q["cov_t0_period"], "tolerance_h": dur / 2,
            **dict(zip(SHAPE, p[2:], strict=True)),
            "toi_period": float(r.pl_orbper), "toi_period_err": float(r.sig_p),
            "toi_t0_bjd": float(r.pl_tranmid), "toi_t0_err": float(r.sig_t0),
            "toi_duration_h": float(r.pl_trandurh), "toi_depth_ppm": float(r.pl_trandep)}


def predict(w, t):
    """Transit nearest to time t [BTJD] and its error, from the new and the TOI ephemerides."""
    n = round((t - bjd_to_btjd(w.t0_bjd)) / w.period)
    new = bjd_to_btjd(w.t0_bjd) + n * w.period
    var = w.t0_err**2 + (n * w.period_err) ** 2 + 2 * n * w.cov_t0_period
    m = round((new - bjd_to_btjd(w.toi_t0_bjd)) / w.toi_period)
    old = bjd_to_btjd(w.toi_t0_bjd) + m * w.toi_period
    return new, float(np.sqrt(max(var, 0.0))), old, float(np.hypot(w.toi_t0_err,
                                                                   m * w.toi_period_err))


def measure(data, w, others, sector):
    """Compare one sector with the prediction. w: line of the frozen table."""
    keep = data["sector"] == sector
    data = {k: v[keep] for k, v in data.items()}
    out = {"toi": str(w.toi), "tid": int(w.tid), "sector": int(sector)}
    if keep.sum() < 100:
        return {**out, "outcome": "not_covered"}
    dur, depth = w.toi_duration_h / 24, w.toi_depth_ppm * 1e-6
    t0, err, old, old_err = predict(w, float(np.median(data["time"])))
    out |= {"t_pred_bjd": float(btjd_to_bjd(t0)), "t_pred_err_min": err * 1440,
            "toi_minus_pred_h": (old - t0) * 24, "toi_err_h": old_err * 24}
    q = np.array([t0, w.period, *(getattr(w, k) for k in SHAPE)], float)
    try:
        f = fit.TransitFit(data, {"t0": t0, "period": w.period}, dur, others, depth)
    except ValueError:  # the predicted transits fall in gaps
        return {**out, "outcome": "not_covered"}
    q[0] = f.tc0
    # from the noise and the window coverage only: it does not depend on a dip being there
    out["expected_snr"] = float(np.sqrt(np.sum(1 / f.windows(q)["err"] ** 2)))
    out["n_transits"] = f.n_transits
    if out["expected_snr"] < MIN_EXPECTED_SNR:
        return {**out, "outcome": "too_weak"}

    t, flat, sig, _ = recover.prepare(data, dur, others, depth)
    y, wt = 1 - flat, 1 / sig**2
    snr, ph = recover._scan(t, y - np.sum(wt * y) / np.sum(wt), wt, t0, w.period,
                            np.exp(w.log_duration_d))
    off = (ph + w.period / 2) % w.period - w.period / 2
    tol = w.tolerance_h / 24
    # the same rule for our prediction, for the TOI table and for a random phase (control)
    rng = np.random.default_rng(zlib.crc32(f"control{w.toi}{sector}".encode()))
    shift = {"new": 0.0, "toi": old - t0, "control": rng.uniform(0.1, 0.9) * w.period}
    j = int(np.argmax(snr))
    out |= {"snr_any": float(snr[j]), "offset_any_h": float(off[j] * 24)}
    for name, d in shift.items():
        near = np.abs((off - d + w.period / 2) % w.period - w.period / 2) <= tol
        here = float(snr[near].max()) if near.any() else 0.0
        out[f"snr_{name}"] = here
        out[f"hit_{name}"] = bool(here >= MIN_SNR
                                  and snr[j] ** 2 - max(here, 0) ** 2 <= MIN_DELTA_CHI2)
    out["outcome"] = "hit" if out["hit_new"] else "miss"
    if out["hit_new"]:
        o = f.timing_by_sector(q)[0]
        if not o["edge"] and o["snr"] > fit.MIN_SECTOR_SNR:
            out |= {"oc_min": o["oc"] * 1440, "oc_err_min": o["err"] * 1440,
                    "z": o["oc"] / np.hypot(o["err"], err)}
    return out


def interval(k, n, level=0.95):
    """Clopper-Pearson interval of a fraction."""
    a = (1 - level) / 2
    return [float(beta.ppf(a, k, n - k + 1)) if k else 0.0,
            float(beta.ppf(1 - a, k + 1, n - k)) if k < n else 1.0]


def summarise(d):
    """Numbers of the protocol. One vote per star: its first sector able to decide."""
    s = {"sectors_measured": len(d), "outcomes": d.outcome.value_counts().to_dict()}
    u = d[d.outcome.isin(["hit", "miss"])].sort_values(["sector", "toi"])
    first = u.drop_duplicates("tid")
    n = len(first)
    s["objects"] = n
    if not n:
        return s
    for name in ("new", "toi", "control"):
        k = int(first[f"hit_{name}"].sum())
        s[f"hits_{name}"] = {"k": k, "fraction": k / n, "interval95": interval(k, n)}
    # objects for which the two ephemerides disagree: the test that separates them
    apart = first[first.toi_minus_pred_h.abs() > 2 * first.tolerance_h]
    s["disagree"] = {"objects": len(apart), "new_right": int(apart.hit_new.sum()),
                     "toi_right": int(apart.hit_toi.sum())}
    z = first.z.dropna() if "z" in first else pd.Series(dtype=float)
    if len(z):
        s["timing"] = {"objects": len(z), "rms_z": float(np.sqrt(np.mean(z**2))),
                       "robust_z": float(1.4826 * np.median(np.abs(z))),
                       "mean_z": float(z.mean()),
                       "beyond_3_safe_sigma": int((z.abs() > 3 * SAFETY).sum()),
                       "median_abs_oc_min": float(first.oc_min.abs().median())}
    s["misses"] = first[first.outcome == "miss"].toi.tolist()
    return s


def _measure_job(a):
    w, others, sectors, lc_dir = a
    if lc_dir is None:
        data, _ = lightcurves.get(int(w.tid))
        return [measure(data, w, others, s) for s in np.unique(data["sector"]) if s in sectors]
    out = []
    for s, p in lightcurves.choose(lightcurves.list_products(int(w.tid))).items():
        if s in sectors:
            # one folder per sector and product, so that a better product replaces an older one
            folder = Path(lc_dir) / f"{s}_{p['provenance_name']}"
            data, log = lightcurves.get(int(w.tid), folder, {s: p})
            m = measure(data, w, others, s) if len(data["time"]) else {
                "toi": w.toi, "tid": int(w.tid), "sector": s, "outcome": "not_covered"}
            why = next((v["error"] for v in log["failed"].values()), "")
            out.append({**m, "product": p["provenance_name"], "file_error": why})
    return out


def run(predictions, sectors, lc_dir=None, workers=8):
    """Measure every listed sector of every object in a table of predictions.

    lc_dir: where to download the new sectors; by default the light curves of the catalogue.
    """
    table, _ = load_tables()
    jobs = []
    for line in predictions.to_dict("records"):
        w = SimpleNamespace(**line)
        r, star = job_rows(table, w.toi)
        jobs.append((w, companions(r, star), set(sectors), lc_dir))
    with ProcessPoolExecutor(workers) as ex:
        rows = [o for v in ex.map(_measure_job, jobs, chunksize=2) for o in v]
    if not rows:
        return pd.DataFrame(), {"sectors_measured": 0}
    d = pd.DataFrame(rows).merge(predictions[["toi", "tolerance_h"]], on="toi")
    return d, summarise(d)


def freeze():
    """Write the predictions: every object of the catalogue with a new ephemeris to use."""
    table, _ = load_tables()
    c = pd.read_csv("catalog.csv", dtype={"toi": str})
    rows = []
    for toi in c[c.action == "use_new_ephemeris"].toi:
        o = json.loads((Path(FITS) / f"{toi}.json").read_text())
        chain = np.load(Path(FITS) / "chains" / f"{toi}.npz")["samples"]
        rows.append(prediction(job_rows(table, toi)[0], o["fit"], chain))
    d = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    d.to_csv(OUT / "predictions.csv", index=False)
    return d


def test(workers=8):
    """The blind test itself, with the sectors that are public today."""
    p = pd.read_csv(OUT / "predictions.csv", dtype={"toi": str})
    d, s = run(p, range(FIRST_SECTOR, LAST_SECTOR + 1), "data/lc_blind", workers)
    d.to_csv(OUT / "results.csv", index=False)
    (OUT / "results.json").write_text(json.dumps(s, indent=2) + "\n")
    return d, s


def _rehearse_job(a):
    r, star, last, out = a
    f = out / f"{r.toi}.json"
    if not f.exists():
        safe_process(r, star, out, last_sector=last)
    o = json.loads(f.read_text())
    if o["status"] != "recovered" or "vetting" in o:
        return
    data, _ = lightcurves.get(int(r.tid))
    keep = data["sector"] <= last
    p = np.median(np.load(out / "chains" / f"{r.toi}.npz")["samples"], axis=0)
    o["vetting"] = vet.signal_checks({k: v[keep] for k, v in data.items()},
                                     float(r.pl_trandurh / 24), companions(r, star),
                                     float(r.pl_trandep * 1e-6), p)
    f.write_text(json.dumps(o, indent=1))


def accepted(o, r):
    """The rules by which the catalogue recommends a new ephemeris, for a rehearsal result."""
    if o["status"] != "recovered":
        return False
    q = o["fit"]
    if vet.flags(q, o["vetting"], o["search"], o["snr_inverted"], r.pl_trandurh):
        return False
    factor, shift = r.lit_period_factor, (q["period"] - o["seed"]["period"]) / o["seed"]["sig_p"]
    half = min(r.pl_trandurh, q["duration_h"]) / 48
    ttv = pd.notna(r.lit_ttv) and bool(r.lit_ttv)
    return bool(abs(shift) <= 8 and not ttv and (pd.isna(factor) or factor == 1)
                and SAFETY * q["sigma_t2030"] <= half)


def rehearse(last=96, workers=8, out="results/rehearsal"):
    """The whole test on old data: refit without the sectors after `last`, then measure them."""
    table, ranked = load_tables()
    out = Path(out)
    jobs, late = [], range(last + 1, FIRST_SECTOR)
    for r in ranked.itertuples():
        f = Path("data/lc") / f"{int(r.tid)}.json"
        s = [int(x) for x in json.loads(f.read_text())["sectors"]] if f.exists() else []
        if any(x <= last for x in s) and any(x in late for x in s):
            jobs.append((*job_rows(table, r.toi), last, out))
    print(f"{len(jobs)} objects to refit", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        for k, _ in enumerate(ex.map(_rehearse_job, jobs), 1):
            if k % 20 == 0:
                print(k, flush=True)
    rows = []
    lit = ranked.set_index("toi")
    for r, *_ in jobs:
        o = json.loads((out / f"{r.toi}.json").read_text())
        if accepted(o, lit.loc[r.toi]):
            chain = np.load(out / "chains" / f"{r.toi}.npz")["samples"]
            rows.append(prediction(r, o["fit"], chain))
    p = pd.DataFrame(rows)
    d, s = run(p, late, workers=workers)
    s = {"last_sector_used": last, "objects_refitted": len(jobs), "accepted": len(p), **s}
    OUT.mkdir(exist_ok=True)
    d.to_csv(OUT / "rehearsal.csv", index=False)
    (OUT / "rehearsal.json").write_text(json.dumps(s, indent=2) + "\n")
    return d, s
