"""Fit a range of ranks in parallel, and assemble the catalogue from the per-object results."""

import json
import os
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path

import numpy as np
import pandas as pd

from . import fit, gaia, lightcurves, literature, notes, propagate, recover, schedule, vet
from .process import companions, judge, reassess, row_seed, safe_process

FITS = "results/fits"
# rms of (fit - reference) / error for Kepler planets in the validation: errors are widened by
# this factor before deciding that an object no longer needs attention
SAFETY = 1.4


def _job(a):
    os.environ["OMP_NUM_THREADS"] = "1"
    r, star, out, max_steps = a
    return safe_process(r, star, out, max_steps=max_steps)


def load_tables():
    table = propagate.propagate(propagate.load_toi("data/raw/toi.csv"))
    ranked = pd.read_csv("results/ranking.csv", dtype={"toi": str})
    return table, ranked


def job_rows(table, toi):
    """The row of one TOI and the rows of its star: all a worker needs, and cheap to send."""
    r = table[table.toi == toi].iloc[0]
    return r, table[table.tid == r.tid]


def fit_ranks(first, last, workers=8, redo=False, out=FITS, restarts=5,
              retry=(), max_steps=12000):
    """Fit every object in a range of ranks. Objects that already have a result are skipped,
    except those whose status is in `retry`.

    When the system kills a worker (typically for lack of memory) the whole pool is lost: what
    is left is started again with fewer workers.
    """
    for k in range(restarts + 1):
        try:
            return _fit_ranks(first, last, max(workers - 2 * k, 2), redo and k == 0, out,
                              {"error", *retry}, max_steps)
        except BrokenProcessPool:
            print(f"a worker was killed; restart {k + 1}", flush=True)
    raise RuntimeError(f"worker pool lost {restarts + 1} times")


def _fit_ranks(first, last, workers, redo, out, retry, max_steps):
    table, ranked = load_tables()
    todo = ranked[ranked["rank"].between(first, last)]
    done = Path(out)
    rows = []
    for r in todo.itertuples():
        f = done / f"{r.toi}.json"
        if not redo and f.exists() and json.loads(f.read_text())["status"] not in retry:
            continue
        rows.append(job_rows(table, r.toi))
    print(f"ranks {first}-{last}: {len(todo)} objects, {len(rows)} to do", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        jobs = {ex.submit(_job, (r, star, out, max_steps)): r.toi for r, star in rows}
        for k, j in enumerate(as_completed(jobs), 1):
            o = j.result()
            f, h = o.get("fit", {}), o.get("search", {})
            print(f"[{k}/{len(rows)}] TOI {o['toi']}: {o['status']} snr={h.get('snr', 0):.1f} "
                  f"loss_new={f.get('loss_ratio_new', float('nan')):.3g} {o.get('message', '')}",
                  flush=True)


def _null_job(a):
    """Search signal-free data: the light curve with its transits removed, at random epochs."""
    r, table, f = a
    q = json.loads(Path(f).read_text())["fit"]
    data, _ = lightcurves.get(int(r.tid))
    dur, depth, s = float(r.pl_trandurh / 24), float(r.pl_trandep * 1e-6), row_seed(r)
    own = {"t0": q["t0_bjd"] - 2457000, "period": q["period"], "sig_t0": q["t0_err"],
           "sig_p": q["period_err"], "dur": max(dur, q["duration_h"] / 24) * 1.2}
    keep = ~recover.mask_other_planets(data["time"], [own])
    data = {k: v[keep] for k, v in data.items()}
    others = companions(r, table)
    t, flat, sig, _ = recover.prepare(data, dur, others, depth)
    rng = np.random.default_rng(zlib.crc32(b"null" + str(r.toi).encode()))
    out = []
    for i in range(5):
        # another period and a random epoch, but the same number of trials and the same noise
        p = s["period"] * rng.uniform(1.05, 1.25)
        t0 = s["t0"] + rng.uniform(0, 1) * p
        h = recover.search(t, flat, sig, t0, p, s["sig_t0"], s["sig_p"], dur)
        w = {"toi": r.toi, "trial": i, "snr": h["snr"], "outcome": "not_recovered"}
        if h["snr"] >= recover.MIN_SNR:
            try:  # every check of the real pipeline except the sampling
                c, *_ = fit.run(data, h, dur, depth, others, screen=lambda c: False)
                w["outcome"] = judge(h, {**c, "converged": True})
            except ValueError as err:
                w["outcome"] = str(err)
            if h["snr_any_phase"] ** 2 - h["snr"] ** 2 > recover.MIN_DELTA_CHI2:
                w["outcome"] = "phase_conflict"
        out.append(w)
    return out


def null_test(first, last, workers=8):
    """What the search and the checks do where there is no planet (accepted objects only)."""
    table, ranked = load_tables()
    rows = []
    for t in ranked[ranked["rank"].between(first, last)].toi:
        f = Path(FITS) / f"{t}.json"
        if f.exists() and json.loads(f.read_text())["status"] == "recovered":
            rows.append((*job_rows(table, t), str(f)))
    with ProcessPoolExecutor(workers) as ex:
        d = pd.DataFrame([w for v in ex.map(_null_job, rows) for w in v])
    d.to_csv("results/null_search.csv", index=False)
    s = {"trials": len(d), "objects": int(d.toi.nunique()),
         "snr_p50_p90_p99_max": [float(x) for x in np.percentile(d.snr, [50, 90, 99, 100])],
         "false_alarm_rate_at_threshold": float((d.snr >= recover.MIN_SNR).mean()),
         "threshold": recover.MIN_SNR, "outcomes": d.outcome.value_counts().to_dict(),
         "accepted": int((d.outcome == "recovered").sum())}
    Path("results/null_search.json").write_text(json.dumps(s, indent=2) + "\n")
    return s


def catalog(out=FITS):
    """Join the ranking with every finished fit. Unprocessed objects keep empty columns."""
    _, ranked = load_tables()
    hours = dict(zip(ranked.toi, ranked.pl_trandurh, strict=True))
    rows = []
    for f in sorted(Path(out).glob("*.json")):
        o = json.loads(f.read_text())
        old = json.dumps(o, indent=1)
        o = reassess(o)
        if json.dumps(o, indent=1) != old:  # stored results always follow the current rules
            f.write_text(json.dumps(o, indent=1))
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
        lin = q.get("linearity")
        w["linearity_p"] = lin["p"] if ok and lin else None
        w["shape_converged"] = q.get("converged") if ok else None
        v = o.get("vetting") or {}
        w["odd_even_z"] = v.get("odd_even_z") if ok else None
        w["flags"] = ""
        if ok and "odd_even_z" in v:
            w["flags"] = ";".join(vet.flags(q, v, h, o.get("snr_inverted"), hours.get(o["toi"])))
        w["half_phase_depth"] = v.get("half_phase_depth") if ok else None
        w["half_phase_z"] = v.get("half_phase_z") if ok else None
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
    c["flags"] = c["flags"].fillna("")
    accepted = c.status == "recovered"
    # the same duration as in loss_ratio; the decision uses the shorter of the two durations
    c["loss_ratio_new"] = c.sigma_t2030 / c.half_duration_days
    c["loss_ratio_safe"] = SAFETY * c.sigma_t2030 / np.minimum(
        c.half_duration_days, c.duration_h / 48)
    # a published prediction that misses the transits seen by TESS, in 2030
    d = c.t2030_bjd - c.lit_t2030_bjd
    d = (d - (d / c.pl_orbper).round() * c.pl_orbper).abs()
    err = np.hypot(SAFETY * c.sigma_t2030, c.lit_sigma_t_days)
    wrong = accepted & (c["flags"] == "") & (d > c.half_duration_days) & (d > 3 * err)
    ttv = c.lit_ttv.eq(True)
    # older papers may contradict the best published value; TESS transits can settle it
    d = c.new_t0_bjd - c.lit_t0_bjd
    n = (d / c.lit_period).round()
    err = np.sqrt(c.lit_t0_err**2 + (n * c.lit_period_err) ** 2 + (SAFETY * c.new_t0_err) ** 2)
    miss = (d - n * c.lit_period).abs()
    confirmed = (accepted & (c["flags"] == "") & c.lit_period_factor.eq(1) & ~wrong
                 & (miss < 3 * err) & (err < c.half_duration_days / 2))
    published = literature.usable(c) & ~wrong
    published |= confirmed & ~ttv & (c.lit_loss_ratio <= 1)
    clash = wrong | (c.lit_conflict.eq(True) & ~confirmed)
    other = c.lit_period_factor.notna() & c.lit_period_factor.ne(1)
    c["flags"] = c["flags"].where(~other, (c["flags"] + ";published_period_differs").str.strip(";"))
    # beyond the 8 sigma that the search was meant to cover: catalogue error or another signal
    far = accepted & (c.period_shift_sigma.abs() > 8)
    c["flags"] = c["flags"].where(~far, (c["flags"] + ";large_period_shift").str.strip(";"))
    distrust = accepted & (c["flags"] != "")
    for name, m in (("ttv", ttv), ("published_conflict", clash)):
        c["flags"] = c["flags"].where(~m, (c["flags"] + ";" + name).str.strip(";"))
    published &= ~distrust
    fixed = accepted & ~distrust & ~ttv & (c.loss_ratio_safe <= 1)
    # signal absent, contradictory or not a clean linear ephemeris: a person should look
    # before telescope time is spent
    look = distrust | ttv | (clash & ~accepted) | c.status.isin([
        "not_recovered", "phase_conflict", "weak_fit", "inconsistent_signal", "not_converged",
        "no_data", "error"])
    c["action"] = np.select(
        [fixed, published, c.status == "not_processed", look],
        ["use_new_ephemeris", "use_published_ephemeris", "not_processed", "review_first"],
        "observe")
    c["newly_rescued"] = fixed & ~published
    c["observe_order"] = c["rank"].where(c.action == "observe").rank()
    c["exofop_comment"] = c.toi.map(notes.load())
    c["exofop_caution"] = c.exofop_comment.map(notes.cautions)
    c = schedule.add(gaia.add(c))
    front = ["rank", "toi", "tid", "tfopwg_disp", "action", "observe_order", "status", "score",
             "loss_ratio", "loss_ratio_new", "loss_ratio_safe", "flags", "newly_rescued",
             "pl_orbper", "sig_p", "pl_tranmid", "sig_t0",
             "new_period", "new_period_err", "new_t0_bjd", "new_t0_err", "cov_t0_period",
             "t2030_bjd", "sigma_t2030", "shift_2030_h", "period_shift_sigma"]
    drop = [x for x in c if x.endswith(("lim", "symerr")) or x in (
        "group", "unusable", "suspect", "lost", "toidisplay", "toipfx", "sectors", "rastr",
        "decstr", "unranked_reason")]
    rest = [x for x in c if x not in front and x not in drop]
    keep = {"ctoi_alias", "ra", "dec", "pl_trandurh", "pl_trandep", "pl_rade", "st_tmag",
            "sigma_t_days", "n_orbits", "half_duration_days", "rowupdate", "phase_unconstrained",
            "top100_frequency", "exofop_comment", "exofop_caution", "next_tess_sector",
            "next_tess_month", *gaia.COLUMNS}
    rest = [x for x in rest if x in keep or x.startswith(("s_", "lit_")) or x in fits]
    c[front + rest].to_csv("catalog.csv", index=False)
    s = {"processed": int((c.status != "not_processed").sum()),
         "status": c.status.value_counts().to_dict(),
         "action": c.action.value_counts().to_dict(),
         "newly_rescued": int(c.newly_rescued.sum()),
         "observe_without_tess": int((c.action.eq("observe") & c.next_tess_sector.isna()).sum()),
         "flags": c["flags"][c["flags"] != ""].str.split(";").explode().value_counts().to_dict(),
         "exofop_caution": c.exofop_caution[c.exofop_caution != ""].str.split(
             ";").explode().value_counts().to_dict(),
         "gaia_companion": c.gaia_companion.value_counts().to_dict()}
    Path("results/catalog_summary.json").write_text(json.dumps(s, indent=2) + "\n")
    return c, s
