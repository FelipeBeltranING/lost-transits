"""Synthetic light curves with known ephemerides, through the same code as real targets."""

import numpy as np
import pytest

from lost_transits import fit, lightcurves, process, recover

P, T0, DUR, K = 3.70012, 1501.234, 0.11, 0.045


def synthetic(noise=4e-4, k=K, seed=3, sectors=((1500, 1), (2230, 28), (2960, 55)), exp=600):
    rng = np.random.default_rng(seed)
    t = np.concatenate([np.arange(a, a + 26, exp / 86400) for a, _ in sectors])
    s = np.concatenate([np.full(len(np.arange(a, a + 26, exp / 86400)), n) for a, n in sectors])
    x = (t - T0 + P / 2) % P - P / 2
    # average the model over the exposure, as the detector does
    sub = np.linspace(-0.5, 0.5, 11) * exp / 86400
    f = np.mean([fit.shape(k, 0.3, DUR, P, 0.3, 0.35, x + d) for d in sub], axis=0)
    f = f * (1 + 2e-3 * np.sin(2 * np.pi * t / 9.0)) + rng.normal(0, noise, len(t))
    return {"time": t, "flux": f, "err": np.full(len(t), noise), "sector": s,
            "exptime": np.full(len(t), float(exp))}


SEED = {"t0": T0 + 0.004, "period": P + 0.0035, "sig_t0": 0.004, "sig_p": 0.002}


def find(d, **kw):
    s = {**SEED, **kw}
    t, f, sig, _ = recover.prepare(d, DUR)
    return recover.search(t, f, sig, s["t0"], s["period"], s["sig_t0"], s["sig_p"], DUR)


def test_shape_duration_and_depth():
    x = np.linspace(-0.1, 0.1, 4001)
    m = fit.shape(K, 0.3, DUR, P, 0.3, 0.35, x)
    assert np.ptp(x[m < 1]) == pytest.approx(DUR, rel=2e-3)
    assert 1 - m.min() == pytest.approx(K**2, rel=0.3)


def test_search_recovers_a_drifted_period():
    h = find(synthetic())
    n = (2960 - T0) / P
    assert h["snr"] > 20
    assert abs(h["period"] - P) * n < DUR / 2
    assert abs((h["t0"] - T0 + P / 2) % P - P / 2) < DUR / 2


def test_search_does_not_find_a_transit_in_noise():
    assert find(synthetic(k=1e-4))["snr"] < recover.MIN_SNR


def test_binning_never_mixes_sectors():
    t = np.array([1.0, 1.001, 1.002, 1.003])
    _, _, n, s = recover.bin_time(t, np.ones(4), np.array([1, 1, 2, 2]), 0.1)
    assert list(n) == [2, 2] and list(s) == [1, 2]


def test_product_choice():
    def p(author, sector, exp, end="_lc.fits"):
        return {"provenance_name": author, "sequence_number": sector, "t_exptime": exp,
                "dataURL": f"mast:x{end}"}
    c = lightcurves.choose([p("QLP", 1, 1800, "_llc.fits"), p("SPOC", 1, 120), p("QLP", 2, 600,
                            "_llc.fits"), p("TESS-SPOC", 2, 600), p("SPOC", 3, 20, "_fast-lc.fits"),
                            p("SPOC", 1, 120, "_dvt.fits"), p("OTHER", 4, 120)])
    assert {s: v["provenance_name"] for s, v in c.items()} == {1: "SPOC", 2: "TESS-SPOC"}


@pytest.mark.slow
def test_fit_is_accurate_and_converged():
    d = synthetic()
    o, x, f, _ = fit.run(d, find(d), DUR, K**2, rng=np.random.default_rng(5))
    n = np.round((o["t0_bjd"] - 2457000 - T0) / P)
    assert o["converged"]
    assert abs(o["t0_bjd"] - 2457000 - T0 - n * P) < 4 * o["t0_err"]
    assert abs(o["period"] - P) < 4 * o["period_err"]
    assert o["rp_rs"] == pytest.approx(K, abs=0.006)
    # epoch chosen at the data centre: T0 and P nearly uncorrelated
    assert abs(o["cov_t0_period"]) < 0.5 * o["t0_err"] * o["period_err"]


def test_signal_carried_by_one_dip_is_inconsistent():
    d = synthetic(k=1e-4)
    d["flux"][np.abs(d["time"] - 2241.0) < DUR / 2] -= 2.2 * K**2
    f = fit.TransitFit(d, {"t0": 2241.0 - 200 * P, "period": P}, DUR, depth=K**2)
    c = f.consistency(np.array([f.tc0, P, K, 0.3, np.log(DUR), 0.3, 0.35]))
    good = {"fit_snr": 20.0, "converged": True}
    assert c["snr_without_strongest"] < process.MIN_LOO_SNR
    assert process.judge({"delta_chi2_second": 99.0}, {**good, **c}) == "inconsistent_signal"


def test_artefact_window_is_rejected_and_transits_kept():
    d = synthetic()
    n = np.round((2241.0 - T0) / P)
    hit = np.abs(d["time"] - T0 - n * P - 0.03) < 0.05
    d["flux"][hit] -= 1.2 * K**2
    f = fit.TransitFit(d, {"t0": T0, "period": P}, DUR, depth=K**2)
    p = np.array([f.tc0, P, K, 0.3, np.log(DUR), 0.3, 0.35])
    assert [k[1] for k in f.bad_windows(p)] == [int(n)]


def test_scattered_sectors_inflate_the_errors():
    oc = [{"epoch": e, "oc": y, "err": 0.001, "snr": 8.0, "edge": False}
          for e, y in ((0, 0.0), (10, 0.008), (20, -0.008), (30, 0.0))]
    assert fit.error_inflation(fit.rephase_chi2(oc)) > 5
    for o in oc:
        o["oc"] = 0.001 + 2e-5 * o["epoch"]  # a straight line only means another P and T0
    assert fit.error_inflation(fit.rephase_chi2(oc)) == 1.0


def test_vetting_sees_absent_transits_and_odd_even_depths():
    from lost_transits import vet
    d = synthetic()
    p = np.array([T0, P, K, 0.3, np.log(DUR), 0.3, 0.35])
    res = {"linearity": None}
    v = vet.signal_checks(d, DUR, (), K**2, p)
    assert vet.flags(res, v) == [] and 0.9 < v["odd_depth"] < 1.1
    # a period that fits the first sectors but not the last one
    off = np.array([T0, P + 0.6 * DUR * P / 1000, *p[2:]])
    assert "missing_transits" in vet.flags(res, vet.signal_checks(d, DUR, (), K**2, off))
    # every second transit half as deep: a binary at twice the period
    n = np.round((d["time"] - T0) / P)
    odd = n % 2 == 1
    d["flux"][odd] = 1 + (d["flux"][odd] - synthetic(k=1e-4)["flux"][odd]) / 2 + (
        synthetic(k=1e-4)["flux"][odd] - 1)
    assert "odd_even_depths" in vet.flags(res, vet.signal_checks(d, DUR, (), K**2, p))
