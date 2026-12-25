"""Parallel download of the light curves for a range of ranks."""

from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

from . import lightcurves


def _one(tic):
    try:
        d, log = lightcurves.get(tic)
        return tic, len(log["sectors"]), len(log["failed"]), ""
    except Exception as err:
        return tic, 0, 0, f"{type(err).__name__}: {err}"[:200]


def download(tics, workers=8):
    tics = list(dict.fromkeys(int(t) for t in tics))
    with ProcessPoolExecutor(workers) as ex:
        jobs = [ex.submit(_one, t) for t in tics]
        for k, j in enumerate(as_completed(jobs), 1):
            tic, ok, bad, err = j.result()
            print(f"[{k}/{len(tics)}] TIC {tic}: {ok} sectors, {bad} failed {err}", flush=True)


def by_rank(first, last, ranking="results/ranking.csv", workers=8):
    r = pd.read_csv(ranking)
    download(r[r["rank"].between(first, last)].tid, workers)
