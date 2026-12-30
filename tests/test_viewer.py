import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from lost_transits import viewer

ROOT = Path(__file__).parents[1]


def dip_centre(y, x0, step):
    y = np.array([0 if v is None else v for v in y], float)
    x = x0 + (np.arange(len(y)) + 0.5) * step
    deep = y < y.min() / 2
    return np.average(x[deep], weights=-y[deep])


def light_curve(t0=1500.3, period=5.0, dur=3.0, sectors=((1500, 1), (1870, 15), (2230, 28))):
    t = np.concatenate([a + np.arange(0, 25, 1 / 144) for a, _ in sectors])
    s = np.concatenate([np.full(25 * 144, n) for _, n in sectors])
    x = (t - t0 + period / 2) % period - period / 2
    return t, np.where(abs(x) < dur / 48, 0.99, 1.0), s


def test_rows_are_centred_and_off_gives_the_shift_of_the_table():
    t, f, s = light_curve()
    true, table = (1500.3, 5.0), (1500.3, 5.001)
    d = viewer.curves(t, f, s, table, true, 3.0)
    assert [r["s"] for r in d["rows"]] == [1, 15, 28]
    for r in d["rows"]:
        assert dip_centre(r["y"], r["x0"], d["step"]) == pytest.approx(0, abs=0.3)
        # the table's period is too long, so the planet arrives before its prediction
        n = (r["t"] - 2457000 - 1500.3) / 5
        assert r["off"] == pytest.approx(-n * 0.001 * 24, abs=0.1)
    assert min(d["new"]) == pytest.approx(-10000, rel=0.02)
    assert min(d["old"]) > -7000  # smeared


def test_without_a_better_ephemeris_only_the_table_is_shown():
    t, f, s = light_curve()
    d = viewer.curves(t, f, s, (1500.3, 5.0), None, 3.0)
    assert "new" not in d and all(r["off"] == 0 for r in d["rows"])


def test_long_series_keep_the_first_and_last_sector():
    t, f, s = light_curve(sectors=[(1500 + 30 * i, i) for i in range(20)])
    names = [r["s"] for r in viewer.curves(t, f, s, (1500.3, 5.0), None, 3.0)["rows"]]
    assert len(names) == viewer.MAX_ROWS and names[0] == 0 and names[-1] == 19


def test_committed_index_agrees_with_the_catalogue(monkeypatch):
    monkeypatch.chdir(ROOT)
    tested = viewer.blind()
    c = pd.read_csv(ROOT / "catalog.csv", dtype={"toi": str})
    objects = json.loads((ROOT / "viewer/data/index.json").read_text("utf-8"))["objects"]
    assert objects == [json.loads(json.dumps(viewer.entry(r, tested))) for r in c.itertuples()]
    files = {p.stem for p in (ROOT / "viewer/data").glob("*.json")} - {"index"}
    assert files == set(c.toi)
