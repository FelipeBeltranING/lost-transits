import numpy as np
import pandas as pd
import pytest

from lost_transits import literature, propagate, rank, timesys


def row(**kw):
    r = dict(toi="1.01", tid=1, tfopwg_disp="PC", pl_orbper=10.0, pl_orbpererr1=1e-3,
             pl_orbpererr2=-1e-3, pl_orbperlim=0, pl_tranmid=2458500.0, pl_tranmiderr1=1e-3,
             pl_tranmiderr2=-1e-3, pl_tranmidlim=0, pl_trandurh=3.0, pl_trandurherr1=0.1,
             pl_trandurherr2=-0.1, pl_trandurhlim=0, pl_trandep=1000.0, pl_rade=2.0, st_tmag=9.0)
    return {**r, **kw}


def run(*rows):
    return propagate.propagate(pd.DataFrame(list(rows)))


def test_target_date_is_2030():
    from astropy.time import Time
    assert Time("2030-01-01T00:00:00", scale="tdb").jd == timesys.TARGET_BJD


def test_time_round_trip_and_guards():
    assert timesys.bjd_to_btjd(2458500.25) == 1500.25
    assert timesys.btjd_to_bjd(1500.25) == 2458500.25
    with pytest.raises(ValueError):
        timesys.bjd_to_btjd(1500.0)
    with pytest.raises(ValueError):
        timesys.btjd_to_bjd(2458500.0)


def test_sigma_by_hand():
    t = run(row()).iloc[0]
    assert t.n_orbits == 401  # ceil(4002.5 / 10)
    assert t.sigma_t_days == pytest.approx(np.sqrt(1e-3**2 + 0.401**2))
    assert t.half_duration_days == pytest.approx(0.0625)
    assert t.lost


def test_threshold_is_half_duration():
    e = 0.0625 / 401
    assert run(row(pl_orbpererr1=e * 1.01, pl_orbpererr2=-e * 1.01, pl_tranmiderr1=1e-9,
                   pl_tranmiderr2=-1e-9)).lost.all()
    assert not run(row(pl_orbpererr1=e * 0.99, pl_orbpererr2=-e * 0.99, pl_tranmiderr1=1e-9,
                       pl_tranmiderr2=-1e-9)).lost.any()


def test_dispositions():
    t = run(*[row(tfopwg_disp=x) for x in ["PC", "APC", "CP", "KP", "FP", "FA", np.nan]])
    assert list(t.tfopwg_disp) == ["PC", "APC", "CP", "KP"]


@pytest.mark.parametrize("change,reason", [
    ({"pl_orbper": np.nan}, "period_missing"),
    ({"pl_orbpererr1": 0.0, "pl_orbpererr2": 0.0}, "period_err_zero"),
    ({"pl_orbpererr1": np.nan}, "period_err_missing"),
    ({"pl_tranmiderr2": np.nan}, "t0_err_missing"),
    ({"pl_trandurh": np.nan}, "duration_missing"),
    ({"pl_orbperlim": 1}, "limit_flag"),
])
def test_unusable_is_reported_not_filled(change, reason):
    t = run(row(**change)).iloc[0]
    assert t.group == "unusable" and reason in t.unusable
    assert not t.lost and np.isnan(t.loss_ratio)


def test_suspect_rows_are_separate():
    t = run(row(pl_trandurh=6617.0)).iloc[0]
    assert t.group == "suspect" and "duration_too_long_for_period" in t.suspect


def test_rank_does_not_impute_and_orders():
    t = run(row(toi="1.01"), row(toi="2.01", pl_rade=np.nan), row(toi="3.01", st_tmag=12.0),
            row(toi="4.01", pl_rade=100.0))
    good, bad = rank.rank(t)
    assert list(good.toi) == ["1.01", "3.01"]
    assert dict(zip(bad.toi, bad.unranked_reason, strict=True)) == {
        "2.01": "radius_missing", "4.01": "radius_implausible"}


def test_scores_are_bounded_and_weights_normalised():
    good, _ = rank.rank(run(row()))
    c = rank.components(good)
    assert ((c >= 0) & (c <= 1)).all(axis=None)
    assert rank.score(c, {k: 7 * v for k, v in rank.WEIGHTS.items()}).iloc[0] == pytest.approx(
        rank.score(c).iloc[0])
    with pytest.raises(ValueError):
        rank.score(c, dict.fromkeys(rank.WEIGHTS, 0))


def test_literature_match_needs_same_star_and_period(tmp_path):
    base = dict(pl_name="x b", tic_id="TIC 1", pl_refname="A", ttv_flag=0,
                pl_orbper=10.0, pl_orbpererr1=1e-6,
                pl_orbpererr2=-1e-6, pl_tranmid=2458500.0, pl_tranmiderr1=1e-4,
                pl_tranmiderr2=-1e-4)
    pd.DataFrame([base, {**base, "pl_name": "x c", "pl_orbper": 20.0}]).to_csv(
        tmp_path / "ps.csv", index=False)
    t = literature.crossmatch(run(row(), row(tid=2)), tmp_path / "ps.csv")
    assert t.lit_name.iloc[0] == "x b" and t.lit_loss_ratio.iloc[0] < 1
    assert pd.isna(t.lit_name.iloc[1])


def test_timing_convergence_is_judged_on_timing():
    from lost_transits.process import timing_converged
    r = {"steps": 12000, "tau_timing": 120, "ess_timing": 2500, "rhat_timing": 1.001,
         "rhat_max": 1.03, "acceptance": 0.3}
    assert timing_converged(r)
    assert not timing_converged({**r, "rhat_timing": 1.05})
    assert not timing_converged({**r, "tau_timing": 700})


def test_vetting_flags():
    from lost_transits import vet
    good = {"missing_sectors": [], "missing_transits": 0, "n_windows": 20, "odd_even_z": 1.0,
            "even_depth": 1.0, "odd_depth": 1.05}
    fit_ok = {"linearity": {"p": 0.4}}
    assert vet.flags(fit_ok, good) == []
    assert vet.flags(fit_ok, {**good, "missing_transits": 2}) == ["missing_transits"]
    assert vet.flags(fit_ok, {**good, "odd_even_z": -8.0, "odd_depth": 0.6}) == ["odd_even_depths"]
    # significant but tiny depth differences are not binaries
    assert vet.flags(fit_ok, {**good, "odd_even_z": 8.0}) == []
    assert vet.flags({"linearity": {"p": 1e-6}}, good) == ["nonlinear_times"]
    half = {**good, "half_phase_depth": 1.0, "half_phase_z": 13.0}
    assert vet.flags(fit_ok, half) == ["signal_at_half_phase"]
    assert vet.flags(fit_ok, good, {"snr": 9.6}, 8.9) == ["noise_as_strong"]
    assert vet.flags({**fit_ok, "duration_h": 41.0}, good, duration_h=15.2) == ["duration_mismatch"]


def test_published_values_that_disagree_are_flagged(tmp_path):
    import pandas as pd

    from lost_transits import literature
    base = {"pl_name": "X b", "tic_id": "TIC 1", "pl_refname": "<a>Someone 2024</a>",
            "pl_orbper": 10.0, "pl_orbpererr1": 1e-5, "pl_orbpererr2": -1e-5,
            "pl_tranmid": 2459000.0, "pl_tranmiderr1": 1e-3, "pl_tranmiderr2": -1e-3,
            "ttv_flag": 0}
    toi = pd.DataFrame([{"tid": 1, "pl_orbper": 10.0, "pl_tranmid": 2458500.0, "sig_t0": 2e-3,
                         "half_duration_days": 0.05}])

    def run(rows):
        f = tmp_path / "ps.csv"
        pd.DataFrame(rows).to_csv(f, index=False)
        return literature.crossmatch(toi, f)
    one = run([base])
    assert literature.usable(one).all() and one.lit_reference[0] == "Someone 2024"
    assert run([base, {**base, "pl_tranmid": 2459000.4}]).lit_conflict[0]
    assert run([{**base, "pl_tranmid": 2459001.4}]).lit_conflict[0]  # misses the TOI epoch
    double = run([{**base, "pl_orbper": 5.0}])  # published at half the TOI period
    assert double.lit_period_factor[0] == 0.5 and not literature.usable(double).any()
    assert run([{**base, "pl_refname": "ExoFOP"}]).lit_loss_ratio.isna().all()
