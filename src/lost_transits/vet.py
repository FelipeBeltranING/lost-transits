"""Checks on an accepted ephemeris, using every covered transit.

The fit drops windows spoiled by artefacts, and a transit that is simply absent looks like one.
Here nothing is dropped: the final model is compared with all windows, so that a wrong or
non-linear ephemeris (a sector without its transits) or an eclipsing binary at twice the
period (odd and even depths differ) shows up. Written after an independent review found one
case of each among the first 100 objects.
"""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import fit, lightcurves
from .process import companions

MIN_MISSING_Z = 3.0  # a sector lacks its transits when the depth is this far below the model
MIN_MISSING_WINDOW_Z = 7.0  # the same for one single transit
MAX_ODD_EVEN_Z = 4.0
MIN_ODD_EVEN_CHANGE = 0.2  # and the depths differ by at least this fraction
MIN_LINEARITY_P = 1e-3
MIN_HALF_PHASE_Z = 5.0  # a dip half an orbit away: half the period, or a secondary eclipse
MIN_HALF_PHASE_DEPTH = 0.2  # relative to the transit; hot planets stay far below this
MIN_OVER_INVERTED = 25.0  # chi-square margin over the best signal of the inverted light curve
MAX_DURATION_RATIO = 2.5


def signal_checks(data, dur, others, depth, p):
    """p: parameter vector of the fit (medians). Amplitudes are in units of the model depth."""
    f = fit.TransitFit(data, {"t0": p[0], "period": p[1]}, dur, others, depth)
    q = np.array(p, float)
    q[0] = f.tc0
    v = f.windows(q)
    ok = np.isfinite(v["err"]) & (v["chi2_red"] < max(3 * np.median(v["chi2_red"]), 2.5))
    sec = np.array([k[0] for k in v["key"]])
    epoch = np.array([k[1] for k in v["key"]])
    amp, w = v["amp"], np.where(ok, 1 / v["err"] ** 2, 0.0)

    def mean(pick):
        s = w[pick].sum()
        return ((amp[pick] * w[pick]).sum() / s, 1 / np.sqrt(s)) if s > 0 else (np.nan, np.inf)

    missing = []
    for s in np.unique(sec):
        a, e = mean(sec == s)
        if a < 0.3 and (1 - a) / e > MIN_MISSING_Z:
            missing.append(int(s))
    single = ok & (amp < 0.3) & ((1 - amp) * np.sqrt(w) > MIN_MISSING_WINDOW_Z)
    (a0, e0), (a1, e1) = mean(epoch % 2 == 0), mean(epoch % 2 == 1)
    d = {"missing_sectors": missing, "missing_transits": int(single.sum()),
         "n_windows": int(ok.sum()),
         "even_depth": float(a0), "odd_depth": float(a1), "odd_even_z": None}
    if np.isfinite(e0) and np.isfinite(e1):
        a, _ = mean(np.ones(len(amp), bool))
        # extra scatter between transits (activity, dilution) widens the comparison
        excess = np.sqrt(max(np.sum((amp - a) ** 2 * w) / max(ok.sum() - 1, 1), 1.0))
        # but half of that scatter is the odd-even difference itself when it is real
        within = np.where(epoch % 2 == 0, a0, a1)
        excess = min(excess, np.sqrt(max(np.sum((amp - within) ** 2 * w)
                                         / max(ok.sum() - 2, 1), 1.0)))
        d["odd_even_z"] = float((a1 - a0) / np.hypot(e0, e1) / excess)
    d["half_phase_depth"], d["half_phase_z"] = half_phase(data, dur, others, depth, p)
    return d


def half_phase(data, dur, others, depth, p):
    """Depth (in units of the transit) and significance of a dip half an orbit after transit."""
    try:
        f = fit.TransitFit(data, {"t0": p[0] + p[1] / 2, "period": p[1]}, dur, others, depth)
    except ValueError:  # that phase was never observed
        return None, None
    q = np.array(p, float)
    q[0] = f.tc0
    v = f.windows(q)
    ok = np.isfinite(v["err"]) & (v["chi2_red"] < max(3 * np.median(v["chi2_red"]), 2.5))
    if not ok.any():
        return None, None
    w = 1 / v["err"][ok] ** 2
    a = (v["amp"][ok] * w).sum() / w.sum()
    excess = np.sqrt(max(np.sum((v["amp"][ok] - a) ** 2 * w) / max(ok.sum() - 1, 1), 1.0))
    return float(a), float(a * np.sqrt(w.sum()) / excess)


def flags(res, v, search=None, inverted=None, duration_h=None):
    """Reasons to distrust an accepted linear ephemeris."""
    out = []
    if v.get("half_phase_z") is not None and v["half_phase_z"] > MIN_HALF_PHASE_Z:
        if v["half_phase_depth"] > MIN_HALF_PHASE_DEPTH:
            out.append("signal_at_half_phase")
    if search and inverted and search["snr"] ** 2 - max(inverted, 0) ** 2 < MIN_OVER_INVERTED:
        out.append("noise_as_strong")
    if duration_h:
        ratio = res["duration_h"] / duration_h
        if max(ratio, 1 / ratio) > MAX_DURATION_RATIO:
            out.append("duration_mismatch")
    # one absent transit in a hundred is a data artefact, one in ten is not
    if v["missing_sectors"] or v["missing_transits"] > 0.02 * v["n_windows"]:
        out.append("missing_transits")
    z = v["odd_even_z"]
    if z is not None and abs(z) > MAX_ODD_EVEN_Z:
        if abs(v["odd_depth"] - v["even_depth"]) > MIN_ODD_EVEN_CHANGE:
            out.append("odd_even_depths")
    lin = res["linearity"]
    if lin and lin["p"] < MIN_LINEARITY_P:
        out.append("nonlinear_times")
    return out


def _job(a):
    r, table, path = a
    o = json.loads(path.read_text())
    chain = path.parent / "chains" / f"{o['toi']}.npz"
    if o["status"] not in ("recovered", "not_converged") or not chain.exists():
        return o["toi"], None
    try:
        data, _ = lightcurves.get(int(r.tid))
        p = np.median(np.load(chain)["samples"], axis=0)
        o["vetting"] = signal_checks(data, float(r.pl_trandurh / 24), companions(r, table),
                                     float(r.pl_trandep * 1e-6), p)
    except Exception as err:
        o["vetting"] = {"message": f"{type(err).__name__}: {err}"[:200]}
    path.write_text(json.dumps(o, indent=1))
    return o["toi"], o["vetting"]


def vet_all(out="results/fits", workers=8, redo=False):
    """Add a `vetting` entry to every accepted result that lacks one."""
    from .batch import job_rows, load_tables
    table, _ = load_tables()
    jobs = []
    for f in sorted(Path(out).glob("*.json")):
        if redo or "vetting" not in json.loads(f.read_text()):
            jobs.append((*job_rows(table, f.stem), f))
    with ProcessPoolExecutor(workers) as ex:
        return {t: v for t, v in ex.map(_job, jobs, chunksize=4) if v}
