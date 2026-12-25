"""Time systems. This is the only module allowed to convert between BJD and BTJD.

TESS light curves store BTJD = BJD_TDB - 2457000. The TOI table stores full BJD; its
documentation does not name the time standard, so we take it to be TDB like the SPOC
products it derives from and test that assumption in the validation step (UTC and TDB
differ by about 69 s, far above the precision of the validation planets).
"""

import numpy as np

BTJD_OFFSET = 2457000.0
TARGET_BJD = 2462502.5  # 2030-01-01T00:00:00


def bjd_to_btjd(bjd):
    bjd = np.asarray(bjd, dtype=float)
    if np.any(bjd < 2.4e6):
        raise ValueError("value is not a full BJD (is it already BTJD?)")
    return bjd - BTJD_OFFSET


def btjd_to_bjd(btjd):
    btjd = np.asarray(btjd, dtype=float)
    if np.any(btjd > 1e5):
        raise ValueError("value is not a BTJD (is it already a full BJD?)")
    return btjd + BTJD_OFFSET
