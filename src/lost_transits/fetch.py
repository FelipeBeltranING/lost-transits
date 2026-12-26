"""Download catalogue tables and record when, from where and what was obtained."""

import datetime as dt
import gzip
import hashlib
import json
from pathlib import Path

import requests

TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
EXOCLOCK = "https://www.exoclock.space/database/planets_json"
EXOFOP = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
QUERIES = {
    "toi": "select * from toi",
    "ps": (
        "select pl_name,tic_id,hostname,default_flag,pl_refname,pl_orbper,pl_orbpererr1,"
        "pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_tsystemref,"
        "pl_trandur,pl_trandep,pl_rade,ttv_flag,tran_flag,sy_tmag,rowupdate "
        "from ps where tran_flag=1"
    ),
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record(name, path, query, manifest, when=None, url=TAP):
    """Add one entry (UTC date, query, hash, size) to the JSON manifest."""
    manifest = Path(manifest)
    data = json.loads(manifest.read_text()) if manifest.exists() else {}
    path = Path(path)
    with path.open(encoding="utf-8") as fh:
        rows = sum(1 for _ in fh) - 1
    data[name] = {
        "url": url, "query": query, "bytes": path.stat().st_size, "rows": rows,
        "downloaded_utc": when or dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "sha256": sha256(path),
    }
    manifest.write_text(json.dumps(data, indent=2) + "\n")
    return data[name]


def fetch(name, raw_dir="data/raw", manifest="data/manifest.json"):
    raw = Path(raw_dir)
    raw.mkdir(parents=True, exist_ok=True)
    resp = requests.get(TAP, params={"query": QUERIES[name], "format": "csv"}, timeout=600)
    resp.raise_for_status()
    if not resp.text.lstrip('"').startswith(("tid", "pl_name")):
        raise RuntimeError(f"unexpected reply from the archive: {resp.text[:200]!r}")
    path = raw / f"{name}.csv"
    path.write_bytes(resp.content)
    return record(name, path, QUERIES[name], manifest)


def snapshot(raw_dir="data/raw", snap_dir="data/snapshot", manifest="data/manifest.json"):
    """Unpack the tables used in the report (kept in git) and check them against the manifest."""
    want = json.loads(Path(manifest).read_text())
    Path(raw_dir).mkdir(parents=True, exist_ok=True)
    for f in sorted(Path(snap_dir).glob("*.gz")):
        path = Path(raw_dir) / f.stem
        path.write_bytes(gzip.decompress(f.read_bytes()))
        if sha256(path) != want[path.stem]["sha256"]:
            raise RuntimeError(f"{path} does not match the manifest")
        print(path, "ok")


def fetch_exofop(raw_dir="data/raw", manifest="data/manifest.json"):
    """ExoFOP's TOI table, used only for the comments of the TESS team."""
    resp = requests.get(EXOFOP, timeout=600)
    resp.raise_for_status()
    if not resp.text.lstrip('"').startswith("TIC ID"):
        raise RuntimeError(f"unexpected reply from ExoFOP: {resp.text[:200]!r}")
    path = Path(raw_dir) / "exofop.csv"
    path.write_bytes(resp.content)
    return record("exofop", path, None, manifest, url=EXOFOP)


def fetch_exoclock(raw_dir="data/raw", manifest="data/manifest.json"):
    """ExoClock's public ephemeris database (JSON), used as a second reference."""
    resp = requests.get(EXOCLOCK, timeout=300)
    resp.raise_for_status()
    n = len(resp.json())
    path = Path(raw_dir) / "exoclock.json"
    path.write_bytes(resp.content)
    m = Path(manifest)
    data = json.loads(m.read_text()) if m.exists() else {}
    data["exoclock"] = {
        "url": EXOCLOCK, "bytes": path.stat().st_size, "rows": n, "sha256": sha256(path),
        "downloaded_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}
    m.write_text(json.dumps(data, indent=2) + "\n")
    return data["exoclock"]
