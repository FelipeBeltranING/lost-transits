"""Find, download and compact every TESS light curve of a target.

One product per sector: SPOC 2-min, else TESS-SPOC (full-frame images), else QLP. Products are
listed through the MAST API (the service behind lightkurve's search) and read with lightkurve,
which applies each pipeline's default quality mask. Times stay in BTJD (TDB).
"""

import json
import os
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import requests

MAST = "https://mast.stsci.edu/api/v0/invoke"
DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file"
PRIORITY = {"SPOC": 0, "TESS-SPOC": 1, "QLP": 2}


def _retry(call, tries=5):
    for k in range(tries):
        try:
            r = call()
            r.raise_for_status()
            return r
        except requests.RequestException:
            if k == tries - 1:
                raise
            time.sleep(3 * 2**k)


def list_products(tic):
    """All time-series observations of a TIC target, one dict each."""
    req = {"service": "Mast.Caom.Filtered", "format": "json", "pagesize": 5000, "page": 1,
           "params": {"columns": "obs_id,provenance_name,sequence_number,t_exptime,dataURL",
                      "filters": [{"paramName": "target_name", "values": [str(tic), f"TIC {tic}"]},
                                  {"paramName": "obs_collection", "values": ["TESS", "HLSP"]},
                                  {"paramName": "dataproduct_type", "values": ["timeseries"]}]}}
    for k in range(6):  # MAST answers HTTP 200 with status ERROR when it is overloaded
        j = _retry(lambda: requests.post(MAST, data={"request": json.dumps(req)},
                                         timeout=120)).json()
        if j.get("status") == "COMPLETE":
            return j["data"]
        time.sleep(5 * 2**k)
    raise RuntimeError(f"MAST query for TIC {tic}: {j.get('status')} {j.get('msg')}")


def choose(products):
    """Best product per sector; skips 20-s data and multi-sector validation files."""
    best = {}
    for p in products:
        url, author = p.get("dataURL") or "", p["provenance_name"]
        if author not in PRIORITY or not url.endswith(("_lc.fits", "_llc.fits")):
            continue
        if author == "SPOC" and round(p["t_exptime"]) != 120:
            continue
        key = (PRIORITY[author], p["t_exptime"])
        s = int(p["sequence_number"])
        if s not in best or key < best[s][0]:
            best[s] = (key, p)
    return {s: best[s][1] for s in sorted(best)}


def read_fits(path, author):
    """Return time [BTJD], relative flux, relative error, exposure [s]."""
    import lightkurve as lk
    from astropy.io import fits

    with fits.open(path) as h:
        hd = h[1].header
        ref = hd.get("BJDREFI", 0) + hd.get("BJDREFF", 0.0)
        system = str(hd.get("TIMESYS", "TDB")).strip()
    if ref != 2457000 or system != "TDB":
        raise ValueError(f"unexpected time system: reference {ref}, {system}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lc = lk.read(str(path), quality_bitmask="default")
    t = np.asarray(lc.time.btjd, float)
    f = np.ma.filled(np.ma.asarray(getattr(lc.flux, "value", lc.flux), float), np.nan)
    e = np.ma.filled(np.ma.asarray(getattr(lc.flux_err, "value", lc.flux_err), float), np.nan)
    ok = np.isfinite(t) & np.isfinite(f)
    t, f, e = t[ok], f[ok], e[ok]
    if len(t) < 100:
        raise ValueError(f"only {len(t)} good cadences")
    med = np.median(f)
    if not med > 0:
        raise ValueError("non-positive median flux")
    return t, f / med, e / med, float(np.median(np.diff(t)) * 86400)


def get(tic, lc_dir="data/lc", products=None):
    """Load the compact light curve of a target, downloading it when needed.

    Returns (arrays, log). FITS files are deleted once read, to bound disk usage.
    products: use only these, one per sector as returned by `choose`.
    """
    lc_dir = Path(lc_dir)
    lc_dir.mkdir(parents=True, exist_ok=True)
    npz, meta = lc_dir / f"{tic}.npz", lc_dir / f"{tic}.json"
    if npz.exists() and meta.exists():
        with np.load(npz) as z:
            return {k: z[k] for k in z.files}, json.loads(meta.read_text())
    chosen = choose(list_products(tic)) if products is None else products
    log = {"tic": int(tic), "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "sectors": {}, "failed": {}}
    parts = []
    for s, p in chosen.items():
        fd, tmp = tempfile.mkstemp(suffix=".fits")
        os.close(fd)
        try:
            q = {"uri": p["dataURL"]}
            r = _retry(lambda q=q: requests.get(DOWNLOAD, params=q, timeout=300))
            Path(tmp).write_bytes(r.content)
            t, f, e, exp = read_fits(tmp, p["provenance_name"])
            parts.append((t, f, e, np.full(len(t), s), np.full(len(t), exp)))
            log["sectors"][s] = {"author": p["provenance_name"], "exptime": round(exp),
                                 "uri": p["dataURL"], "cadences": len(t)}
        except Exception as err:  # recorded and reported; the other sectors remain usable
            log["failed"][s] = {"author": p["provenance_name"], "uri": p["dataURL"],
                                "error": f"{type(err).__name__}: {err}"[:300]}
        finally:
            Path(tmp).unlink(missing_ok=True)
    if parts:
        arr = [np.concatenate(x) for x in zip(*parts, strict=True)]
        order = np.argsort(arr[0], kind="stable")
        keys = ("time", "flux", "err", "sector", "exptime")
        kinds = (np.float64, np.float32, np.float32, np.int16, np.float32)
        data = {k: a[order].astype(d) for k, a, d in zip(keys, arr, kinds, strict=True)}
    else:
        data = {k: np.array([]) for k in ("time", "flux", "err", "sector", "exptime")}
    # network failures are retried next time; files that are unusable are not
    if all(v["error"].startswith("ValueError") for v in log["failed"].values()):
        np.savez_compressed(npz, **data)
        meta.write_text(json.dumps(log, indent=1))
    log["sectors"] = {str(k): v for k, v in log["sectors"].items()}
    return data, log
