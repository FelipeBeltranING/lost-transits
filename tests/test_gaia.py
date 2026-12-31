from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from lost_transits import gaia

ROOT = Path(__file__).parents[1]


def test_mass_of_known_companions():
    # Jupiter moves the Sun 12.5 m/s in 11.86 years
    assert gaia.companion_mass(0.01246, 4332.6, 0.0, 1.0) == pytest.approx(1 / 1047.6, rel=0.01)
    # equal stars of one solar mass in a 10 day orbit: 2 pi a / P each
    v = 2 * np.pi * (2 * (10 / 365.25) ** 2) ** (1 / 3) / 2 * 1.495979e8 / (10 * 86400)
    assert gaia.companion_mass(v, 10.0, 0.0, 1.0) == pytest.approx(1.0, rel=0.01)


def test_periods_match_once_half_and_double():
    p = np.array([5.0, 5.01, 2.5, 10.02, 5.2, 5.2])
    m = gaia.multiple(p, np.array([1e-3] * 5 + [0.1]), np.full(6, 5.0))
    assert np.array_equal(m, [1, 1, 0.5, 2, np.nan, 1], equal_nan=True)


@pytest.mark.parametrize("behind", [False, True])
def test_eclipse_falls_when_the_star_neither_comes_nor_goes_from_the_centre(behind):
    """The eclipse is where the companion crosses the line of sight: velocity e cos(w) K."""
    period, tp, e, w = 12.0, 3.3, 0.4, 70.0
    t = gaia.EPOCH + np.linspace(0, period, 200001)
    m = 2 * np.pi * (t - gaia.EPOCH - tp) / period
    u = m.copy()
    for _ in range(100):
        u = m + e * np.sin(u)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(u / 2), np.sqrt(1 - e) * np.cos(u / 2))
    angle = nu + np.radians(w)
    t0 = t[np.argmax((-1 if behind else 1) * np.sin(angle))]  # companion nearest or farthest
    assert gaia.eclipse_phase(period, tp, e, w, t0, behind) == pytest.approx(0, abs=1e-3)
    assert abs(gaia.eclipse_phase(period, tp, e, w, t0, not behind)) > 0.1


def test_catalogue_carries_the_gaia_columns():
    g = pd.read_csv(ROOT / gaia.FILE, dtype={"toi": str})
    c = pd.read_csv(ROOT / "catalog.csv", dtype={"toi": str})
    assert set(g.gaia_companion.dropna()) == set(gaia.KINDS)
    same = c[c.gaia_companion == "transit_period"]
    assert (same.gaia_companion_msun > 0.03).all() and not same.tfopwg_disp.isin(["CP", "KP"]).any()
    assert c.gaia_companion_msun.notna().sum() == len(same)
    # the TESS team gives 0.121 solar masses for this one
    assert same.set_index("toi").gaia_companion_msun["121.01"] == pytest.approx(0.121, abs=0.02)
