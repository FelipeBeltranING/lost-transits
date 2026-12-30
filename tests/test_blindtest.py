"""The blind test must reject wrong predictions as readily as it accepts good ones."""

import pandas as pd
import pytest
from test_fit import DUR, T0, K, P, synthetic

from lost_transits import blindtest


def line(shift=0.0, k=K, **kw):
    w = {"toi": "1.01", "tid": 1, "period": P, "period_err": 1e-5, "t0_bjd": 2457000 + T0 + shift,
         "t0_err": 1e-3, "cov_t0_period": 0.0, "tolerance_h": DUR * 12, "rp_rs": k, "impact": 0.3,
         "log_duration_d": -2.207, "q1": 0.3, "q2": 0.35, "toi_period": P,
         "toi_period_err": 1e-3, "toi_t0_bjd": 2457000 + T0 + 0.8, "toi_t0_err": 1e-3,
         "toi_duration_h": DUR * 24, "toi_depth_ppm": K**2 * 1e6}
    return next(pd.DataFrame([{**w, **kw}]).itertuples())


@pytest.fixture(scope="module")
def sector():
    return synthetic(sectors=((2960, 110),))


def test_good_prediction_is_a_hit(sector):
    o = blindtest.measure(sector, line(), [], 110)
    assert o["outcome"] == "hit" and not o["hit_toi"] and not o["hit_control"]
    assert abs(o["oc_min"]) < 5 * o["oc_err_min"] + 1


def test_wrong_prediction_is_a_miss_and_the_dip_is_located(sector):
    o = blindtest.measure(sector, line(shift=-0.5), [], 110)
    assert o["outcome"] == "miss"
    assert o["offset_any_h"] == pytest.approx(12, abs=0.5)


def test_absent_transit_is_a_miss():
    o = blindtest.measure(synthetic(k=1e-4, sectors=((2960, 110),)), line(), [], 110)
    assert o["outcome"] == "miss"


def test_weak_transit_decides_nothing():
    d = synthetic(k=0.008, sectors=((2960, 110),))
    assert blindtest.measure(d, line(k=0.008), [], 110)["outcome"] == "too_weak"


def test_one_vote_per_star():
    row = {"toi": "1.01", "tid": 1, "sector": 111, "outcome": "miss", "hit_new": False,
           "hit_toi": False, "hit_control": False, "toi_minus_pred_h": 9.0, "tolerance_h": 1.0}
    d = pd.DataFrame([row, {**row, "sector": 110, "outcome": "hit", "hit_new": True},
                      {**row, "tid": 2, "outcome": "too_weak"}])
    s = blindtest.summarise(d)
    assert s["objects"] == 1 and s["hits_new"]["k"] == 1
    assert s["disagree"] == {"objects": 1, "new_right": 1, "toi_right": 0}


def test_transits_in_a_gap_decide_nothing(sector):
    x = (sector["time"] - T0 + P / 2) % P - P / 2
    d = {k: v[abs(x) > 2 * DUR] for k, v in sector.items()}
    assert blindtest.measure(d, line(), [], 110)["outcome"] == "not_covered"
