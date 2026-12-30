"""Which new sectors should see each object, and the first transit predicted in each.

For information only: the test uses the sectors that turn out to exist. Needs `pip install
tess-point`, whose Year 9 pointings are those published by MIT (provisional).
"""

import contextlib
import io
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import tess_stars2px

from lost_transits import blindtest

c = pd.read_csv("catalog.csv", dtype={"toi": str}).set_index("toi")
p = pd.read_csv(blindtest.OUT / "predictions.csv", dtype={"toi": str})
sky = tess_stars2px.TESS_Spacecraft_Pointing_Data()
middle = dict(zip(sky.sectors, sky.midtimes, strict=True))
stars = p.drop_duplicates("tid")
with contextlib.redirect_stdout(io.StringIO()):
    seen = tess_stars2px.tess_stars2px_function_entry(
        stars.tid.values, c.ra[stars.toi].values, c.dec[stars.toi].values, scInfo=sky)
rows = []
for tid, sector in sorted({(int(t), int(s)) for t, s in zip(seen[0], seen[3], strict=True)}):
    if not blindtest.FIRST_SECTOR <= sector <= blindtest.LAST_SECTOR:
        continue
    for line in p[p.tid == tid].to_dict("records"):
        new, err, old, old_err = blindtest.predict(
            SimpleNamespace(**line), middle[sector] - 2457000)
        rows.append({"toi": line["toi"], "sector": sector,
                     "transit_near_middle_bjd": np.round(new + 2457000, 5),
                     "error_min": round(err * 1440, 2),
                     "toi_table_minus_ours_h": round((old - new) * 24, 2),
                     "toi_table_error_h": round(old_err * 24, 2)})
d = pd.DataFrame(rows).sort_values(["sector", "toi"])
d.to_csv(blindtest.OUT / "schedule.csv", index=False)
print(d.toi.nunique(), "objects,", len(d), "object-sectors", file=sys.stderr)
