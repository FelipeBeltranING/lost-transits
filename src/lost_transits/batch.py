"""Fit a range of ranks in parallel, and assemble the catalogue from the per-object results."""

import json
import os
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path

import numpy as np
import pandas as pd

from . import lightcurves, propagate, recover
from .process import companions, reassess, row_seed, safe_process

FITS = "results/fits"


def _job(a):
    os.environ["OMP_NUM_THREADS"] = "1"
    return safe_process(*a)


def load_tables():
    table = propagate.propagate(propagate.load_toi("data/raw/toi.csv"))
    ranked = pd.read_csv("results/ranking.csv", dtype={"toi": str})
    return table, ranked


def job_rows(table, toi):
    """The row of one TOI and the rows of its star: all a worker needs, and cheap to send."""
    r = table[table.toi == toi].iloc[0]
    return r, table[table.tid == r.tid]


def fit_ranks(first, last, workers=8, redo=False, out=FITS, restarts=5):
    """Fit every object in a range of ranks. Objects that already have a result are skipped.

    When the system kills a worker (typically for lack of memory) the whole pool is lost: what
    is left is started again with fewer workers.
    """
    for k in range(restarts + 1):
        try:
            return _fit_ranks(first, last, max(workers - 2 * k, 2), redo and k == 0, out)
        except BrokenProcessPool:
            print(f"a worker was killed; restart {k + 1}", flush=True)
    raise RuntimeError(f"worker pool lost {restarts + 1} times")


def _fit_ranks(first, last, workers, redo, out):
    table, ranked = load_tables()
    todo = ranked[ranked["rank"].between(first, last)]
    done = Path(out)
    rows = []
    for r in todo.itertuples():
        f = done / f"{r.toi}.json"
        if not redo and f.exists() and json.loads(f.read_text())["status"] != "error":
            continue
        rows.append(job_rows(table, r.toi))
    print(f"ranks {first}-{last}: {len(todo)} objects, {len(rows)} to do", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        jobs = {ex.submit(_job, (r, star, out)): r.toi for r, star in rows}
        for k, j in enumerate(as_completed(jobs), 1):
            o = j.result()
            f, h = o.get("fit", {}), o.get("search", {})
            print(f"[{k}/{len(rows)}] TOI {o['toi']}: {o['status']} snr={h.get('snr', 0):.1f} "
                  f"loss_new={f.get('loss_ratio_new', float('nan')):.3g} {o.get('message', '')}",
                  flush=True)


def _null_job(a):
    """Search signal-free data: the light curve with its transit removed, at random epochs."""
    r, table = a
    try:
        data, _ = lightcurves.get(int(r.tid))
        dur, s = float(r.pl_trandurh / 24), row_seed(r)
        t, flat, sig, _ = recover.prepare(data, dur, companions(r, table),
                                             float(r.pl_trandep * 1e-6))
        rng = np.random.default_rng(zlib.crc32(b"null" + str(r.toi).encode()))
        out = []
        for _ in range(5):
            # a wrong period and a random epoch, but the same number of trials and same noise
            p = s["period"] * rng.uniform(1.05, 1.25)
            t0 = s["t0"] + rng.uniform(0.15, 0.85) * p
            h = recover.search(t, flat, sig, t0, p, s["sig_t0"], s["sig_p"], dur)
            out.append(h["snr"])
        return r.toi, out
    except Exception:
        return r.toi, []


def null_test(first, last, workers=8):
    """Distribution of the best SNR where there is no planet: checks the detection threshold."""
    table, ranked = load_tables()
    tois = ranked[ranked["rank"].between(first, last)].toi
    rows = [job_rows(table, t) for t in tois]
    with ProcessPoolExecutor(workers) as ex:
        res = list(ex.map(_null_job, rows))
    d = pd.DataFrame([(t, s) for t, v in res for s in v], columns=["toi", "snr"])
    d.to_csv("results/null_search.csv", index=False)
    s = {"trials": len(d), "objects": int(d.toi.nunique()),
         "snr_p50_p90_p99_max": [float(x) for x in np.percentile(d.snr, [50, 90, 99, 100])],
         "false_alarm_rate_at_threshold": float((d.snr >= recover.MIN_SNR).mean()),
         "threshold": recover.MIN_SNR}
    Path("results/null_search.json").write_text(json.dumps(s, indent=2) + "\n")
    return s


def catalog(out=FITS):
    """Join the ranking with every finished fit. Unprocessed objects keep empty columns."""
    _, ranked = load_tables()
    rows = []
    for f in sorted(Path(out).glob("*.json")):
        o = reassess(json.loads(f.read_text()))
        q, h = o.get("fit") or {}, o.get("search") or {}
        ok = o["status"] == "recovered"
        z = (q["period"] - o["seed"]["period"]) / o["seed"]["sig_p"] if "period" in q else None
        last = max((int(s) for s in o.get("sectors", {}) if int(s) < 1000), default=np.nan)
        w = {"toi": o["toi"], "status": o["status"], "search_snr": h.get("snr"),
             "delta_chi2_second_period": h.get("delta_chi2_second"),
             "n_sectors_available": len(o.get("sectors", {})), "last_sector": last,
             "n_sectors_failed": len(o.get("failed_sectors", {}))}
        # corrected ephemerides are published only for accepted solutions
        for c in ("period", "period_err", "t0_bjd", "t0_err", "cov_t0_period", "t2030_bjd",
                  "sigma_t2030", "loss_ratio_new", "rp_rs", "rp_rs_err", "duration_h", "fit_snr",
                  "n_transits", "steps", "tau_max", "rhat_max", "acceptance", "error_inflation",
                  "snr_without_strongest", "depth_p", "n_windows_rejected"):
            w["new_" + c if c in ("period", "period_err", "t0_bjd", "t0_err") else c] = (
                q.get(c) if ok else None)
        w["period_shift_sigma"] = z if ok else None
        w["shift_2030_h"] = None
        if ok:
            r = ranked[ranked.toi == o["toi"]]
            if len(r):
                r = r.iloc[0]
                n = np.round((q["t2030_bjd"] - r.pl_tranmid) / q["period"])
                w["shift_2030_h"] = (q["t2030_bjd"] - r.pl_tranmid - n * r.pl_orbper) * 24
        rows.append(w)
    fits = pd.DataFrame(rows)
    c = ranked.merge(fits, on="toi", how="left") if len(fits) else ranked.assign(status=None)
    c["status"] = c.status.fillna("not_processed")
    fixed = (c.status == "recovered") & (c.loss_ratio_new <= 1)
    published = c.lit_loss_ratio <= 1
    # signal absent, contradictory or swamped by stellar activity in the TESS data: a person
    # should look before telescope time is spent
    unseen = c.status.isin(["not_recovered", "phase_conflict", "weak_fit",
                            "inconsistent_signal"])
    c["action"] = np.select(
        [fixed, published, c.status == "not_processed", unseen],
        ["use_new_ephemeris", "use_published_ephemeris", "not_processed", "review_first"],
        "observe")
    c["observe_order"] = c["rank"].where(c.action == "observe").rank()
    front = ["rank", "toi", "tid", "tfopwg_disp", "action", "observe_order", "status", "score",
             "loss_ratio", "loss_ratio_new", "pl_orbper", "sig_p", "pl_tranmid", "sig_t0",
             "new_period", "new_period_err", "new_t0_bjd", "new_t0_err", "cov_t0_period",
             "t2030_bjd", "sigma_t2030", "shift_2030_h", "period_shift_sigma"]
    drop = [x for x in c if x.endswith(("lim", "symerr")) or x in (
        "group", "unusable", "suspect", "lost", "toidisplay", "toipfx", "sectors", "rastr",
        "decstr", "unranked_reason")]
    rest = [x for x in c if x not in front and x not in drop]
    keep = {"ctoi_alias", "ra", "dec", "pl_trandurh", "pl_trandep", "pl_rade", "st_tmag",
            "sigma_t_days", "n_orbits", "half_duration_days", "rowupdate", "phase_unconstrained",
            "top100_frequency"}
    rest = [x for x in rest if x in keep or x.startswith(("s_", "lit_")) or x in fits]
    c[front + rest].to_csv("catalog.csv", index=False)
    s = {"processed": int((c.status != "not_processed").sum()),
         "status": c.status.value_counts().to_dict(), "action": c.action.value_counts().to_dict()}
    Path("results/catalog_summary.json").write_text(json.dumps(s, indent=2) + "\n")
    return c, s
