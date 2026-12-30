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
    out = d.groupby("tid").sector.agg(next_tess_sector="min",
                                      tess_sectors=lambda s: " ".join(map(str, s)))
    out.insert(1, "next_tess_month", [Time(middle[s], format="jd").strftime("%Y-%m")
                                      for s in out.next_tess_sector])
    out.to_csv(FILE, lineterminator="\n")
    return out


def add(c):
    """Add next_tess_sector and next_tess_month to a table; empty when TESS is not due back."""
    s = pd.read_csv(FILE).set_index("tid")
    return c.assign(next_tess_sector=c.tid.map(s.next_tess_sector),
                    next_tess_month=c.tid.map(s.next_tess_month))
