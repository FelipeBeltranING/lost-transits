"""Data and local server of the web viewer in viewer/ (plain HTML and JavaScript).

`build` writes viewer/data/index.json (one entry per catalogue row) and one small file per object
with binned light curves. They are committed, so the page works without the raw light curves.
"""

import functools
import http.server
import json
import webbrowser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from . import lightcurves, recover, timesys
from .process import companions

OUT = Path("viewer")
MAX_ROWS = 8  # sectors drawn per object; the first and the last are always among them
COLUMNS = {  # catalogue column -> (short key, decimals)
    "rank": ("rank", 0), "toi": ("toi", None), "tid": ("tic", 0), "ra": ("ra", 4),
    "dec": ("dec", 4), "tfopwg_disp": ("disp", None),
    "action": ("action", None), "observe_order": ("order", 0), "status": ("status", None),
    "flags": ("flags", None), "pl_rade": ("radius", 2), "st_tmag": ("tmag", 2),
    "pl_trandurh": ("dur", 3), "pl_trandep": ("depth", 0), "loss_ratio": ("ratio", 2),
    "pl_orbper": ("p", 7), "sig_p": ("ep", 8), "pl_tranmid": ("t0", 6), "sig_t0": ("et0", 6),
    "n_sectors_available": ("sectors", 0), "n_transits": ("transits", 0),
    "exofop_comment": ("note", None), "exofop_caution": ("caution", None),
    "next_tess_sector": ("next", 0), "next_tess_month": ("nextm", None),
    "gaia_companion": ("gaia", None), "gaia_companion_msun": ("gaiam", 2)}
FIT = ("new_period", "new_period_err", "new_t0_bjd", "new_t0_err", "cov_t0_period")
LIT = ("lit_period", "lit_period_err", "lit_t0_bjd", "lit_t0_err")


def second_ephemeris(r):
    """The ephemeris shown against the TOI table: the published one when the catalogue
    recommends it, else our refit, else none."""
    kind = "lit" if r.action == "use_published_ephemeris" else "fit"
    v = [getattr(r, k) for k in (LIT if kind == "lit" else FIT)]
    if any(pd.isna(x) for x in v):
        return None
    e = {"kind": kind, "p": round(v[0], 8), "ep": float(f"{v[1]:.6g}"), "t0": round(v[2], 6),
         "et0": float(f"{v[3]:.6g}"), "cov": float(f"{v[4]:.6g}") if kind == "fit" else 0.0}
    if kind == "lit":
        e["ref"] = r.lit_reference
    return e


def wrap(x, period):
    return (x + period / 2) % period - period / 2


def binned(x, y, lo, hi, step, period):
    """Mean of y in bins of x, in ppm; None where empty. The folded curve repeats every period."""
    n = max(1, int(np.ceil((hi - lo) / step)))
    xx = np.concatenate([x + k * period for k in (-2, -1, 0, 1, 2)])
    yy = np.tile(y, 5)
    i = np.floor((xx - lo) / step).astype(int)
    ok = (i >= 0) & (i < n)
    c = np.bincount(i[ok], minlength=n)
    s = np.bincount(i[ok], yy[ok], minlength=n)
    return [int(round(v / m * 1e6)) if m else None for v, m in zip(s, c, strict=True)]


def curves(t, flux, sector, old, new, dur):
    """Folded light curves, in hours from the predicted mid-transit.

    old and new are (t0, period) in days; new may be None. Every sector is folded with the better
    ephemeris; `off` is where its transit falls with the old one. Sliding a row by `off` therefore
    turns one view into the other.
    """
    y, h = flux - 1, 24
    good = new or old
    epoch = np.round((t - good[0]) / good[1])
    x = (t - good[0] - epoch * good[1]) * h
    shift = wrap(good[0] + epoch * good[1] - old[0], old[1]) * h
    names = np.unique(sector)
    # offsets near half a period can wrap inside a sector, so take the one of its middle transit
    off = {}
    for s in names:
        q = np.flatnonzero(sector == s)
        off[s] = float(shift[q[len(q) // 2]])
    p = good[1] * h
    width = min(p / 2, max(6 * dur, 1.25 * max(map(abs, off.values())) + 2.5 * dur))
    step = max(dur / 6, 2 * width / 280)
    if len(names) > MAX_ROWS:
        names = names[np.unique(np.linspace(0, len(names) - 1, MAX_ROWS).round().astype(int))]
    rows = []
    for s in names:
        q, o = sector == s, off[s]
        lo, hi = -width - max(o, 0), width - min(o, 0)
        rows.append({"s": int(s), "t": round(timesys.btjd_to_bjd(float(np.median(t[q]))), 2),
                     "off": round(o, 3), "x0": round(lo, 4),
                     "y": binned(x[q], y[q], lo, hi, step, p)})
    fine = max(dur / 8, 2 * width / 280)
    x_old = wrap(t - old[0], old[1]) * h
    out = {"w": round(width, 3), "step": round(step, 5), "rows": rows, "fine": round(fine, 5),
           "old": binned(x_old, y, -width, width, fine, old[1] * h)}
    if new:
        out["new"] = binned(x, y, -width, width, fine, p)
    return out


def _job(a):
    r, others, new, out = a
    data, _ = lightcurves.get(int(r.tid))
    dur = r.pl_trandurh / 24
    t, flat, _, sec = recover.prepare(data, dur, others, r.pl_trandep * 1e-6)
    d = curves(t, flat, sec, (timesys.bjd_to_btjd(r.pl_tranmid), r.pl_orbper),
               new and (timesys.bjd_to_btjd(new["t0"]), new["p"]), r.pl_trandurh)
    Path(out).write_text(json.dumps(d, separators=(",", ":")), encoding="utf-8", newline="\n")


def blind():
    """First sector and month of the blind test for each object that takes part in it."""
    s = pd.read_csv("blindtest/schedule.csv", dtype={"toi": str}).sort_values("sector")
    month = pd.read_csv("data/tess_sectors.csv").set_index("sector").month
    return {t: [int(n), month[n]] for t, n in s.drop_duplicates("toi")[["toi", "sector"]].values}


def entry(r, tested=None):
    e = {}
    for col, (key, digits) in COLUMNS.items():
        v = getattr(r, col)
        if not pd.isna(v):
            e[key] = v if digits is None else int(v) if digits == 0 else round(float(v), digits)
    if tested and r.toi in tested:
        e["blind"] = tested[r.toi]
    new = second_ephemeris(r)
    return {**e, "new": new} if new else e


def write_index(c):
    tested = blind()
    index = [entry(r, tested) for r in c.itertuples()]
    date = json.loads(Path("data/manifest.json").read_text())["toi"]["downloaded_utc"][:10]
    (OUT / "data/index.json").write_text(
        json.dumps({"date": date, "objects": index}, separators=(",", ":"), ensure_ascii=False),
        encoding="utf-8", newline="\n")
    return index


def build(workers=8, only=None):
    """only: rewrite the curves of these TOIs; the index is always written whole."""
    from .batch import load_tables
    table, _ = load_tables()
    c = pd.read_csv("catalog.csv", dtype={"toi": str})
    (OUT / "data").mkdir(parents=True, exist_ok=True)
    rows = list(c.itertuples())
    index = write_index(c)
    jobs = [(table[table.toi == r.toi].iloc[0][["toi", "tid", "pl_orbper", "pl_tranmid",
                                               "pl_trandurh", "pl_trandep"]],
             companions(r, table[table.tid == r.tid]), e.get("new"),
             str(OUT / "data" / f"{r.toi}.json")) for r, e in zip(rows, index, strict=True)
            if only is None or r.toi in only]
    with ProcessPoolExecutor(workers) as ex:
        list(ex.map(_job, jobs, chunksize=8))
    return len(index)


def serve(port=8000, open_browser=True):
    """Serve the viewer on this computer only. Browsers do not let a page opened as a file
    read its data."""
    h = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(OUT))
    with http.server.ThreadingHTTPServer(("127.0.0.1", port), h) as s:
        url = f"http://127.0.0.1:{s.server_port}/"
        print(f"Viewer at {url} (Ctrl+C to stop)", flush=True)
        if open_browser:
            webbrowser.open(url)
        try:
            s.serve_forever()
        except KeyboardInterrupt:
            pass
