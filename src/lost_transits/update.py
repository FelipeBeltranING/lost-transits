"""Keep the catalogue up to date: refit the objects for which TESS has published new sectors.

The method is the one that built the catalogue. Each object starts again from the TOI table and uses
every sector, so an updated result does not depend on the previous one, which serves only to report
what changed. The frozen files of blindtest/ are never read or written here.
"""

import json
import tempfile
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from . import lightcurves, vet, viewer
from .batch import FITS, SAFETY, catalog, job_rows, load_tables
from .process import safe_process

LOG = Path("updates/changes.csv")
SUMMARY = Path("updates/latest.md")
WORK = Path("results/update")  # results wait here until the whole star has succeeded
LONG = 40000  # steps for chains that need more, as in the original catalogue


def known_sectors(tois, fits=FITS):
    """Sectors already used, or found unusable, for every TOI of a star."""
    sets = []
    for t in tois:
        f = Path(fits) / f"{t}.json"
        o = json.loads(f.read_text()) if f.exists() else {}
        bad = {s for s, v in o.get("failed_sectors", {}).items()
               if v["error"].startswith("ValueError")}  # network failures deserve another try
        sets.append({int(s) for s in o.get("sectors", {})} | {int(s) for s in bad})
    return set.intersection(*sets)


def new_products(tic, known):
    """Best light curve of each sector that the catalogue has not used yet."""
    return {s: p for s, p in lightcurves.choose(lightcurves.list_products(tic)).items()
            if s not in known}


def extend(tic, products, lc_dir="data/lc"):
    """Add new sectors to the local light curve of a star, or download all when there is none."""
    npz, meta = Path(lc_dir) / f"{tic}.npz", Path(lc_dir) / f"{tic}.json"
    if npz.exists() and meta.exists():
        log = json.loads(meta.read_text())
        products = {s: p for s, p in products.items() if str(s) not in log["sectors"]}
        if not products:
            return
        with tempfile.TemporaryDirectory() as tmp:
            data, more = lightcurves.get(tic, tmp, products)
        with np.load(npz) as z:
            old = {k: z[k] for k in z.files}
        # a star without any light curve so far has empty arrays of no particular type
        both = {k: np.concatenate([old[k], data[k]]).astype(data[k].dtype) for k in data}
        order = np.argsort(both["time"], kind="stable")
        log["sectors"] |= more["sectors"]
        log["failed"] |= {str(s): v for s, v in more["failed"].items()}
        log["updated_utc"] = more["downloaded_utc"]
        failed = more["failed"]
    else:
        _, log = lightcurves.get(tic, lc_dir)
        both, failed = None, log["failed"]
    lost = [v["error"] for v in failed.values() if not v["error"].startswith("ValueError")]
    if lost:  # an incomplete light curve must not replace a good result
        raise OSError(lost[0])
    if both is not None:
        np.savez_compressed(npz, **{k: v[order] for k, v in both.items()})
        meta.write_text(json.dumps(log, indent=1))


def _star_job(a):
    """Refit every ranked TOI of one star. Returns (tic, error message or None)."""
    tic, products, rows = a
    try:
        extend(tic, products)
        done = []
        for r, star in rows:
            o = safe_process(r, star, WORK)
            if o["status"] == "not_converged":
                o = safe_process(r, star, WORK, max_steps=LONG)
            if o["status"] in ("error", "no_data"):
                raise RuntimeError(f"TOI {r.toi}: {o['status']} {o.get('message', '')}")
            vet._job((r, star, WORK / f"{r.toi}.json"))
            done.append(str(r.toi))
    except Exception as err:  # the star keeps its previous result and is tried again next time
        return tic, f"{type(err).__name__}: {err}"[:300]
    (Path(FITS) / "chains").mkdir(parents=True, exist_ok=True)
    for t in done:
        chain = Path("chains") / f"{t}.npz"
        (Path(FITS) / chain).unlink(missing_ok=True)
        if (WORK / chain).exists():
            (WORK / chain).replace(Path(FITS) / chain)
        (WORK / f"{t}.json").replace(Path(FITS) / f"{t}.json")
    return tic, None


def moved(old, new):
    """Shift of the transit between two of our ephemerides, in units of the old error widened by
    the safety factor, at the time of the new reference transit. None if either is missing."""
    if pd.isna(old.new_period) or pd.isna(new.new_period):
        return None
    n = round((new.new_t0_bjd - old.new_t0_bjd) / old.new_period)
    var = old.new_t0_err**2 + (n * old.new_period_err) ** 2 + 2 * n * old.cov_t0_period
    d = new.new_t0_bjd - old.new_t0_bjd - n * old.new_period
    return float(d / (SAFETY * np.sqrt(max(var, 1e-12) + new.new_t0_err**2)))


def compare(old, new, sectors, date):
    """One line per refitted object: what it was and what it is now."""
    a, b = old.set_index("toi"), new.set_index("toi")
    rows = []
    for toi, s in sectors.items():
        x, y = a.loc[toi], b.loc[toi]
        z = moved(x, y)
        rows.append({"date": date, "toi": toi, "tid": int(y.tid),
                     "new_sectors": " ".join(map(str, s)), "action_before": x.action,
                     "action_now": y.action, "status_before": x.status, "status_now": y.status,
                     "loss_ratio_before": x.loss_ratio_new, "loss_ratio_now": y.loss_ratio_new,
                     "shift_sigma": z})
    return pd.DataFrame(rows)


def summarise(d, failed, waiting):
    """Text for the person who decides whether to accept the update."""
    fixed = d[(d.action_before != d.action_now) & (d.action_now == "use_new_ephemeris")]
    worse = d[(d.action_before == "use_new_ephemeris") & (d.action_now != "use_new_ephemeris")]
    odd = d[d.shift_sigma.abs() > 3]
    out = [f"{len(d)} objects refitted with new TESS sectors on {d.date.iloc[0]}.", "",
           f"- **{len(fixed)}** now have an ephemeris to use and did not before.",
           f"- **{len(worse)}** had one and no longer do. Look at these first.",
           f"- **{len(odd)}** moved by more than 3 of their (widened) errors. Look at these too."]
    if waiting:
        out.append(f"- {waiting} stars with new sectors wait for the next run.")
    if failed:
        out.append(f"- {len(failed)} stars failed and keep their previous result.")
    for title, t in (("Newly solved", fixed), ("No longer solved", worse),
                     ("Moved more than expected", odd)):
        if len(t):
            out += ["", f"## {title}", "", "| TOI | New sectors | Before | Now | Shift (sigma) |",
                    "|---|---|---|---|---|"]
            out += [f"| {r.toi} | {r.new_sectors} | {r.action_before} | {r.action_now} | "
                    f"{'' if pd.isna(r.shift_sigma) else format(r.shift_sigma, '+.1f')} |"
                    for r in t.itertuples()]
    if failed:
        out += ["", "## Failed", ""] + [f"- TIC {t}: {e}" for t, e in failed.items()]
    return "\n".join(out) + "\n"


def run(workers=8, max_stars=None, check=False):
    """Look for new sectors, refit, and rebuild the catalogue and the pages that depend on it."""
    table, ranked = load_tables()
    stars = {int(t): list(g.toi) for t, g in ranked.groupby("tid", sort=False)}  # by priority
    with ThreadPoolExecutor(8) as ex:
        def look(t):
            try:
                return new_products(t, known_sectors(stars[t])), None
            except Exception as err:
                return {}, f"{type(err).__name__}: {err}"[:300]
        found = dict(zip(stars, ex.map(look, stars), strict=True))
    failed = {t: e for t, (_, e) in found.items() if e}
    todo = [(t, p) for t, (p, _) in found.items() if p]
    print(f"{len(stars)} stars checked, {len(todo)} with new sectors, {len(failed)} not answered",
          flush=True)
    if len(failed) > len(stars) / 10:
        raise SystemExit("MAST does not answer; nothing was changed")
    if check or not todo:
        return None
    now, waiting = todo[:max_stars], len(todo) - len(todo[:max_stars])
    old = pd.read_csv("catalog.csv", dtype={"toi": str})
    jobs = [(t, p, [job_rows(table, x) for x in stars[t]]) for t, p in now]
    with ProcessPoolExecutor(workers) as ex:
        for k, (t, err) in enumerate(ex.map(_star_job, jobs), 1):
            print(f"[{k}/{len(jobs)}] TIC {t}: {err or 'done'}", flush=True)
            if err:
                failed[t] = err
    sectors = {x: sorted(p) for t, p in now if t not in failed for x in stars[t]}
    if not sectors:
        raise SystemExit("every star failed; nothing was changed")
    catalog()
    new = pd.read_csv("catalog.csv", dtype={"toi": str})
    d = compare(old, new, sectors, datetime.now(UTC).strftime("%Y-%m-%d"))
    LOG.parent.mkdir(exist_ok=True)
    d.to_csv(LOG, mode="a", header=not LOG.exists(), index=False, lineterminator="\n")
    SUMMARY.write_text(summarise(d, failed, waiting), encoding="utf-8", newline="\n")
    viewer.build(workers, only=set(sectors))
    from .report import build
    build()
    return d
