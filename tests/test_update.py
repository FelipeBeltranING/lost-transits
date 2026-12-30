import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from lost_transits import lightcurves, update


def arrays(sector, t0):
    n = 5
    return {"time": t0 + np.arange(n, dtype=np.float64), "flux": np.ones(n, np.float32),
            "err": np.ones(n, np.float32), "sector": np.full(n, sector, np.int16),
            "exptime": np.full(n, 120, np.float32)}


def test_known_sectors_include_unusable_files_but_not_network_failures(tmp_path):
    (tmp_path / "1.01.json").write_text(json.dumps({
        "sectors": {"5": ["SPOC", 120]},
        "failed_sectors": {"6": {"error": "ValueError: empty"}, "7": {"error": "Timeout: x"}}}))
    (tmp_path / "1.02.json").write_text(json.dumps({"sectors": {"5": [], "6": [], "7": []}}))
    assert update.known_sectors(["1.01"], tmp_path) == {5, 6}
    assert update.known_sectors(["1.01", "1.02"], tmp_path) == {5, 6}
    assert update.known_sectors(["1.01", "9.01"], tmp_path) == set()  # one was never fitted


def test_new_sectors_are_added_to_the_local_light_curve(tmp_path, monkeypatch):
    np.savez(tmp_path / "3.npz", **arrays(5, 100.0))
    (tmp_path / "3.json").write_text(json.dumps({"sectors": {"5": {}}, "failed": {}}))
    asked = []

    def get(tic, folder, products):
        asked.append(list(products))
        return arrays(110, 900.0), {"sectors": {"110": {}}, "failed": {}, "downloaded_utc": "now"}
    monkeypatch.setattr(lightcurves, "get", get)
    update.extend(3, {5: {}, 110: {}}, tmp_path)
    z = np.load(tmp_path / "3.npz")
    assert asked == [[110]] and set(z["sector"]) == {5, 110} and len(z["time"]) == 10
    assert list(json.loads((tmp_path / "3.json").read_text())["sectors"]) == ["5", "110"]
    update.extend(3, {110: {}}, tmp_path)  # nothing left to download
    assert len(asked) == 1


def test_a_failed_download_leaves_the_light_curve_alone(tmp_path, monkeypatch):
    np.savez(tmp_path / "3.npz", **arrays(5, 100.0))
    (tmp_path / "3.json").write_text(json.dumps({"sectors": {"5": {}}, "failed": {}}))
    monkeypatch.setattr(lightcurves, "get", lambda *a: (arrays(110, 900.0), {
        "sectors": {}, "failed": {110: {"error": "ConnectionError: x"}}, "downloaded_utc": ""}))
    with pytest.raises(OSError):
        update.extend(3, {110: {}}, tmp_path)
    assert set(np.load(tmp_path / "3.npz")["sector"]) == {5}


def test_shift_is_measured_in_widened_errors_of_the_old_ephemeris():
    old = SimpleNamespace(new_period=10.0, new_period_err=0.001, new_t0_bjd=2460000.0,
                          new_t0_err=0.003, cov_t0_period=0.0)
    new = SimpleNamespace(new_period=10.001, new_t0_bjd=2460040.014, new_t0_err=0.0)
    assert update.moved(old, new) == pytest.approx(0.014 / (1.4 * 0.005))
    assert update.moved(SimpleNamespace(new_period=np.nan), new) is None


def test_summary_puts_the_lost_solutions_where_they_are_seen():
    row = {"tid": 1, "status": "recovered", "loss_ratio_new": .1, "new_period": 10.0,
           "new_period_err": 1e-3, "new_t0_bjd": 2460000.0, "new_t0_err": 1e-3,
           "cov_t0_period": 0.0}
    old = pd.DataFrame([{**row, "toi": "1.01", "action": "use_new_ephemeris"},
                        {**row, "toi": "2.01", "action": "observe"}])
    new = old.assign(action=["review_first", "use_new_ephemeris"])
    d = update.compare(old, new, {"1.01": [110], "2.01": [110, 111]}, "2027-01-05")
    text = update.summarise(d, {}, 0)
    assert "**1** now have" in text and "**1** had one and no longer do" in text
    assert "| 2.01 | 110 111 | observe | use_new_ephemeris | +0.0 |" in text
