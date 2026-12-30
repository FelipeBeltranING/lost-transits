"""When will TESS look at each object again?

Uses the pointings distributed with tess-point (`pip install tess-point`), which follow the
provisional plan of the mission. The result is stored in the repository, so the package is needed
only to update it. A scheduled star can still fall in a gap or give too weak a signal.
"""

import contextlib
import io
from pathlib import Path

import numpy as np
import pandas as pd

FIRST, LAST = 110, 134  # after the data used here, up to the end of Year 10
FILE = Path("data/tess_schedule.csv")
MONTHS = Path("data/tess_sectors.csv")
DELAY = 3  # full-frame light curves come out some sectors after the first ones


def build():
    """Write one line per star of the catalogue that lies in a future sector."""
    import tess_stars2px as tess
    from astropy.time import Time
    c = pd.read_csv("results/ranking.csv").drop_duplicates("tid")
    sky = tess.TESS_Spacecraft_Pointing_Data()
    middle = dict(zip(sky.sectors, sky.midtimes, strict=True))
    with contextlib.redirect_stdout(io.StringIO()):
        r = tess.tess_stars2px_function_entry(c.tid.values, c.ra.values, c.dec.values, scInfo=sky)
    d = pd.DataFrame({"tid": np.asarray(r[0], int), "sector": np.asarray(r[3], int)})
    d = d[d.sector.between(FIRST, LAST)].drop_duplicates().sort_values(["tid", "sector"])
    out = d.groupby("tid").sector.agg(tess_sectors=lambda s: " ".join(map(str, s)))
    out.to_csv(FILE, lineterminator="\n")
    pd.DataFrame([(s, Time(middle[s], format="jd").strftime("%Y-%m"))
                  for s in range(FIRST, LAST + 1)], columns=["sector", "month"]).to_csv(
        MONTHS, index=False, lineterminator="\n")
    return out


def add(c):
    """Add next_tess_sector and next_tess_month to a table; empty when TESS is not due back.

    A sector is past once the star has it, or once much later ones are out and the star has not.
    """
    plan = pd.read_csv(FILE).set_index("tid").tess_sectors.map(lambda s: [*map(int, s.split())])
    month = pd.read_csv(MONTHS).set_index("sector").month
    latest = c.last_sector.max() - DELAY
    c = c.assign(next_tess_sector=[
        next((s for s in plan.get(t, []) if not s <= last and s > latest), np.nan)
        for t, last in zip(c.tid, c.last_sector, strict=True)])
    return c.assign(next_tess_month=c.next_tess_sector.map(month))
