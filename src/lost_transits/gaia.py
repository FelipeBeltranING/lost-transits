"""Companion stars that Gaia DR4 finds around the stars of the catalogue.

`data/gaia_dr4.csv` is written by scripts/gaia.py, which asks the Gaia archive. When the velocity
of the star repeats with the period of the transits, what transits is a star or a brown dwarf. This
is a caution: like the ExoFOP comments, it never changes `action`.
"""

from pathlib import Path

import numpy as np
import pandas as pd

FILE = Path("data/gaia_dr4.csv")
EPOCH = 2457936.875  # BJD of 2017.5, the zero of the periastron times of DR4
COLUMNS = ("gaia_dr4_id", "gaia_companion", "gaia_companion_msun")
KINDS = ("transit_period", "other_orbit", "acceleration")


def companion_mass(k, period, ecc, m1):
    """Mass of the companion [Msun] seen edge-on. k: velocity semi-amplitude [km/s], period [d]."""
    f = 1.0361e-7 * (1 - np.asarray(ecc) ** 2) ** 1.5 * np.asarray(k) ** 3 * np.asarray(period)
    m2 = np.full(np.shape(f), 0.1)
    for _ in range(200):
        m2 = (f * (m1 + m2) ** 2) ** (1 / 3)
    return m2


def multiple(gaia_period, gaia_err, period):
    """1, 0.5 or 2 when the orbit has the period of the transits, half or double; else nan."""
    ratio, out = np.asarray(gaia_period / period), np.full(np.shape(gaia_period), np.nan)
    tol = np.maximum(0.003, 3 * np.asarray(gaia_err / gaia_period))
    for v in (0.5, 2.0, 1.0):
        out[np.abs(ratio / v - 1) < tol] = v
    return out


def eclipse_phase(period, t_periastron, ecc, arg_periastron, t0, behind=False):
    """Time of the eclipse in the Gaia orbit minus the transit time t0 [BJD], in orbits.

    behind: take the eclipse of the companion instead of the one of the measured star.
    """
    nu = (-1 if behind else 1) * np.pi / 2 - np.radians(arg_periastron)
    e = np.asarray(ecc)
    u = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    x = (EPOCH + t_periastron - t0) / period + (u - e * np.sin(u)) / (2 * np.pi)
    return x - np.round(x)


def add(c):
    """Add gaia_dr4_id, gaia_companion and gaia_companion_msun to the catalogue."""
    g = pd.read_csv(FILE, dtype={"toi": str}).set_index("toi")
    return c.assign(**{k: c.toi.map(g[k]) for k in g})
