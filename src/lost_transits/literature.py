"""Check whether a TOI that looks lost has a better published ephemeris.

"Lost" is a statement about the TOI table. Confirmed planets often have a refined ephemeris
in the archive's Planetary Systems (ps) table; those need a table update, not telescope time.
"""

import numpy as np
import pandas as pd

from .propagate import n_orbits, sigma_t


def load_ps(path):
    ps = pd.read_csv(path)
    ps["tid"] = pd.to_numeric(ps.tic_id.str.replace("TIC", "").str.strip(), errors="coerce")
    ps["sig_p"] = np.maximum(ps.pl_orbpererr1.abs(), ps.pl_orbpererr2.abs())
    ps["sig_t0"] = np.maximum(ps.pl_tranmiderr1.abs(), ps.pl_tranmiderr2.abs())
    # rows without a published, positive error say nothing about precision
    return ps[(ps.sig_p > 0) & (ps.sig_t0 > 0) & (ps.pl_orbper > 0) & (ps.pl_tranmid > 2.4e6)]


def crossmatch(t, ps_path):
    """Attach the published ephemeris with the smallest sigma_T in 2030 (same TIC, P within 1%)."""
    ps = load_ps(ps_path).copy()
    ps["sig2030"] = sigma_t(ps.sig_t0, ps.sig_p, n_orbits(ps.pl_tranmid, ps.pl_orbper))
    rows = []
    groups = dict(tuple(ps.groupby("tid")))
    for i, r in t.iterrows():
        g = groups.get(r.tid)
        if g is None:
            continue
        g = g[(g.pl_orbper / r.pl_orbper - 1).abs() < 0.01]
        if len(g):
            b = g.loc[g.sig2030.idxmin()]
            rows.append((i, b.pl_name, b.sig2030, b.sig2030 / r.half_duration_days))
    m = pd.DataFrame(rows, columns=["i", "lit_name", "lit_sigma_t_days", "lit_loss_ratio"])
    return t.join(m.set_index("i"))


def summary(t):
    has = t.lit_loss_ratio.notna()
    return {"lost_with_published_ephemeris": int(has.sum()),
            "of_which_not_lost_when_published_used": int((t.lit_loss_ratio <= 1).sum())}
