"""Validation on confirmed planets whose reference ephemerides predate and exclude TESS.

The ten planets were fixed before any of them was fitted. They span the depths of the lost
TOIs, and three of them (K2-18 b, WASP-182 b, XO-5 b) look lost in the TOI table itself. Each
starts from its TOI row degraded to 20 times the loss threshold, so the test covers the
recovery of a lost ephemeris and not only the fit.
"""

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from . import literature, propagate
from .process import row_seed, safe_process
from .timesys import TARGET_BJD

PLANETS = {  # name: (TOI, reference label in the archive)
    "Kepler-93 b": ("5979.01", "HOLCZER_ET_AL__2016"),
    "Kepler-68 b": ("1290.01", "HOLCZER_ET_AL__2016"),
    "K2-100 b": ("5071.01", "BARRAG_AACUTE_N_ET_AL__2019"),
    "Kepler-94 b": ("6006.01", "HOLCZER_ET_AL__2016"),
    "GJ 1132 b": ("667.01", "SOUTHWORTH_ET_AL__2017"),
    "K2-18 b": ("5555.01", "BENNEKE_ET_AL__2019"),
    "HAT-P-11 b": ("1144.01", "HOLCZER_ET_AL__2016"),
    "WASP-182 b": ("2199.01", "NIELSEN_ET_AL__2019"),
    "XO-5 b": ("5373.01", None),
    "TrES-2 b": ("2140.01", None),
}
DEGRADE = 20.0


def references():
    ps = literature.load_ps("data/raw/ps.csv")
    ps["ref"] = ps.pl_refname.str.extract(r"refstr=(\S+)")[0]
    ps["year"] = pd.to_numeric(ps.ref.str.extract(r"_(\d{4})")[0])
    out = {}
    for name, (toi, ref) in PLANETS.items():
        g = ps[(ps.pl_name == name) & (ps.year <= 2019)
               & ps.pl_tsystemref.astype(str).str.startswith("BJD")].copy()
        if ref:
            g = g[g.ref == ref]
        g["s"] = np.hypot(g.sig_t0, (2460000 - g.pl_tranmid) / g.pl_orbper * g.sig_p)
        out[name] = (toi, g.loc[g.s.idxmin()])
    return out


def degrade(r, rng):
    """Inflate the TOI errors to DEGRADE times the threshold and move P and T0 accordingly."""
    s = row_seed(r)
    s["sig_p"] = DEGRADE * r.half_duration_days / r.n_orbits
    s["period"] += rng.normal() * s["sig_p"]
    s["t0"] += rng.normal() * s["sig_t0"]
    return s


def _job(a):
    os.environ["OMP_NUM_THREADS"] = "1"
    return safe_process(*a)


def validate(workers=10, out="results/validation"):
    table = propagate.propagate(propagate.load_toi("data/raw/toi.csv"))
    refs, rng = references(), np.random.default_rng(2030)
    jobs = []
    for toi, _ in refs.values():
        r = table[table.toi == toi].iloc[0]
        jobs.append((r, table, out, degrade(r, rng)))
    with ProcessPoolExecutor(workers) as ex:
        res = list(ex.map(_job, jobs))
    exo = {k.replace("-", "").replace("_", "").lower(): v for k, v in
           json.loads(Path("data/raw/exoclock.json").read_text()).items()}
    rows = []
    for (name, (toi, ref)), o in zip(refs.items(), res, strict=True):
        w = {"planet": name, "toi": toi, "reference": ref.ref, "status": o["status"],
             "time_system": ref.pl_tsystemref}
        f = o.get("fit")
        if f:
            n = np.round((f["t0_bjd"] - ref.pl_tranmid) / ref.pl_orbper)
            sr = np.hypot(ref.sig_t0, n * ref.sig_p)
            dt = f["t0_bjd"] - (ref.pl_tranmid + n * ref.pl_orbper)
            dp = f["period"] - ref.pl_orbper
            toi_row = table[table.toi == toi].iloc[0]
            w |= {"n_orbits_between": int(n), "dt_min": dt * 1440,
                  "fit_err_min": f["t0_err"] * 1440,
                  "ref_err_min": sr * 1440, "z_t": dt / np.hypot(f["t0_err"], sr),
                  "dp_s": dp * 86400, "z_p": dp / np.hypot(f["period_err"], ref.sig_p),
                  "sigma_t2030_min": f["sigma_t2030"] * 1440, "loss_ratio_toi": toi_row.loss_ratio,
                  "loss_ratio_new": f["loss_ratio_new"], "fit_snr": f["fit_snr"],
                  "n_sectors": f["n_sectors"], "converged": f["converged"],
                  "error_inflation": f["error_inflation"]}
            e = exo.get(name.replace(" ", "").replace("-", "").lower())
            if e:  # second reference: covers TESS too, so not independent of the fit
                n = np.round((f["t0_bjd"] - e["ephem_mid_time"]) / e["ephem_period"])
                d2 = f["t0_bjd"] - e["ephem_mid_time"] - n * e["ephem_period"]
                s2 = np.hypot(e["ephem_mid_time_e1"], n * e["ephem_period_e1"])
                w |= {"exoclock_dt_min": d2 * 1440, "exoclock_err_min": s2 * 1440,
                      "exoclock_z": d2 / np.hypot(s2, f["t0_err"])}
        rows.append(w)
    d = pd.DataFrame(rows)
    d.to_csv(Path(out) / "validation.csv", index=False)
    z = d[["z_t", "z_p"]].to_numpy(float).ravel()
    z = z[np.isfinite(z)]
    s = {"target_bjd": TARGET_BJD, "n_planets": len(d), "n_fitted": int(d.z_t.notna().sum()),
         "max_abs_z": float(np.abs(z).max()), "rms_z": float(np.sqrt(np.mean(z**2))),
         "within_1_sigma": float(np.mean(np.abs(z) < 1)),
         "within_2_sigma": float(np.mean(np.abs(z) < 2))}
    (Path(out) / "summary.json").write_text(json.dumps(s, indent=2) + "\n")
    return d, s
