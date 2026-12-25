"""Injection and recovery: are the quoted timing errors honest?

A synthetic transit with a known ephemeris is put into the real light curve of a ranked TOI
(its own transits and those of its companions removed), the starting ephemeris is degraded
as in the validation, and the standard search and fit are run. pull = (fit - truth) / error.
"""

import json
import os
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from . import fit, lightcurves, recover, vet
from .batch import job_rows, load_tables
from .process import companions, judge, row_seed


def inject(r, table, rng, snr_range=(8, 40)):
    data, _ = lightcurves.get(int(r.tid))
    dur, own = float(r.pl_trandurh / 24), row_seed(r)
    # remove the real planet when its phase is known; period changes hide the rest
    known = [{**own, "dur": dur}] + companions(r, table)
    keep = ~recover.mask_other_planets(data["time"], known)
    data = {k: v[keep] for k, v in data.items()}
    period = own["period"] * rng.uniform(1.04, 1.2)
    t0 = own["t0"] + rng.uniform(0, 1) * period
    snr = float(np.exp(rng.uniform(*np.log(snr_range))))
    t, _, sig, _ = recover.prepare(data, dur)
    x = (t - t0 + period / 2) % period - period / 2
    inside = np.abs(x) < dur / 2
    if inside.sum() < 5:
        raise ValueError("injected planet never transits in the data")
    k = float(np.sqrt(snr / np.sqrt(np.sum(1 / sig[inside] ** 2))))
    b = float(rng.uniform(0, 0.8))
    grid = np.linspace(-dur, dur, 2001)
    m = fit.shape(k, b, dur, period, 0.3, 0.35, grid)
    x = (data["time"] - t0 + period / 2) % period - period / 2
    e = data["exptime"] / 86400
    cum = np.concatenate([[0], np.cumsum(0.5 * (m[1:] + m[:-1])) * (grid[1] - grid[0])])
    model = np.ones(len(x))
    near = np.abs(x) < dur - 0.03 if dur > 0.06 else np.abs(x) < 0.75 * dur
    model[near] = ((np.interp(x[near] + e[near] / 2, grid, cum)
                    - np.interp(x[near] - e[near] / 2, grid, cum)) / e[near])
    data = {**data, "flux": data["flux"] * model}
    truth = {"t0": t0, "period": period, "k": k, "b": b, "snr_injected": snr}
    return data, truth, dur


def _job(a):
    r, table, i = a
    os.environ["OMP_NUM_THREADS"] = "1"
    rng = np.random.default_rng(zlib.crc32(f"inject{r.toi}-{i}".encode()))
    w = {"toi": r.toi, "trial": i}
    try:
        data, tr, dur = inject(r, table, rng)
        w |= tr
        sp, st = float(r.sig_p), min(float(r.sig_t0), dur / 4)
        seed = (tr["t0"] + rng.normal() * st, tr["period"] + rng.normal() * sp)
        depth = tr["k"] ** 2 * float(np.exp(rng.normal(0, 0.15)))  # catalogue depth, 15% off
        t, flat, sig, _ = recover.prepare(data, dur, depth=depth)
        h = recover.search(t, flat, sig, seed[0], seed[1], st, sp, dur)
        w |= {"search_snr": h["snr"], "delta_chi2_second": h["delta_chi2_second"]}
        if h["snr"] < recover.MIN_SNR:
            return {**w, "outcome": "missed"}
        o, x, _, _ = fit.run(data, h, dur, depth, rng=rng, screen=lambda c: judge(
            h, {**c, "converged": True}) == "recovered")
        if x is None:
            return {**w, "outcome": judge(h, o), "fit_snr": o["fit_snr"]}
        n = np.round((o["t0_bjd"] - 2457000 - tr["t0"]) / tr["period"])
        dt = o["t0_bjd"] - 2457000 - tr["t0"] - n * tr["period"]
        n30 = np.round((o["t2030_bjd"] - 2457000 - tr["t0"]) / tr["period"])
        d30 = o["t2030_bjd"] - 2457000 - tr["t0"] - n30 * tr["period"]
        v = vet.signal_checks(data, dur, (), depth, np.median(x, axis=0))
        return {**w, "outcome": judge(h, o), "fit_snr": o["fit_snr"],
                "flags": ";".join(vet.flags(o, v)), "odd_even_z": v["odd_even_z"],
                "snr_without_strongest": o["snr_without_strongest"], "depth_p": o["depth_p"],
                "n_windows_rejected": o["n_windows_rejected"], "n_transits": o["n_transits"],
                "dt_min": dt * 1440, "err_min": o["t0_err"] * 1440, "z_t0": dt / o["t0_err"],
                "z_period": (o["period"] - tr["period"]) / o["period_err"],
                "z_2030": d30 / o["sigma_t2030"], "duration_h": dur * 24,
                "wrong_period": bool(abs(o["period"] - tr["period"]) * max(abs(n), 1) > dur)}
    except Exception as err:
        return {**w, "outcome": "error", "message": f"{type(err).__name__}: {err}"[:200]}


def calibrate(first=1, last=100, trials=1, workers=10, start=0, out="results/injections"):
    table, ranked = load_tables()
    tois = ranked[ranked["rank"].between(first, last)].toi
    jobs = [(*job_rows(table, t), i) for t in tois
            for i in range(start, start + trials)]
    with ProcessPoolExecutor(workers) as ex:
        d = pd.DataFrame(ex.map(_job, jobs))
    d.to_csv(f"{out}.csv", index=False)
    s = summary(d)
    Path(f"{out}.json").write_text(json.dumps(s, indent=2) + "\n")
    return d, s


def summary(d):
    g = d[d.outcome == "recovered"]
    s = {"outcomes": d.outcome.value_counts().to_dict(),
         "wrong_period_among_recovered": int(g.wrong_period.sum())}
    if "flags" in g:
        bad = g["flags"].fillna("") != ""
        s["flagged"] = int(bad.sum())
        g = g[~bad]
        s["wrong_period_after_flags"] = int(g.wrong_period.sum())
    for name, q in {"all": g, "snr<12": g[g.fit_snr < 12],
                    "snr 12-20": g[g.fit_snr.between(12, 20)], "snr>20": g[g.fit_snr > 20]}.items():
        s[name] = {"n": len(q)}
        for c in ("z_t0", "z_period", "z_2030"):
            z = q[c].dropna().to_numpy()
            if len(z) > 3:
                s[name][c] = {"rms": float(np.sqrt(np.mean(z**2))), "mean": float(z.mean()),
                              "robust_sd": float(1.4826 * np.median(np.abs(z - np.median(z)))),
                              "p68_abs": float(np.percentile(np.abs(z), 68.3)),
                              "p95_abs": float(np.percentile(np.abs(z), 95.4))}
    return s
