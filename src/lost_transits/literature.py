"""Check whether a TOI that looks lost has a better published ephemeris.

"Lost" is a statement about the TOI table. Confirmed planets often have a refined ephemeris
in the archive's Planetary Systems (ps) table; those need a table update, not telescope time.
"""

import re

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


def _offset(a, b, period):
    """Difference between two transit times, modulo the period."""
    d = a - b
    return abs(d - np.round(d / period) * period)


def _multiple(g, r, own_periods):
    """Published rows at 1/3, 1/2, 2 or 3 times the TOI period whose transits fall on its epoch."""
    for k in (0.5, 2.0, 1 / 3, 3.0):
        m = g[(g.pl_orbper / r.pl_orbper / k - 1).abs() < 0.002]
        # not when that period belongs to another planet of the star
        m = m[[not (abs(p / own_periods - 1) < 0.01).any() for p in m.pl_orbper]]
        if len(m):
            p = np.minimum(m.pl_orbper, r.pl_orbper)
            n = (r.pl_tranmid - m.pl_tranmid) / m.pl_orbper
            err = np.sqrt(m.sig_t0**2 + (n * m.sig_p) ** 2 + r.sig_t0**2)
            d = r.pl_tranmid - m.pl_tranmid
            on = (d - np.round(d / p) * p).abs() < 3 * err + r.half_duration_days
            if on.any():
                return m[on], round(k, 3)
    return g.iloc[:0], 1.0


def crossmatch(t, ps_path):
    """Attach the published ephemeris with the smallest sigma_T in 2030 (same TIC, P within 1%).

    A small quoted error is not proof of a good ephemeris, so `lit_conflict` marks objects whose
    usable published values disagree with each other in 2030, or with the TOI epoch, by more
    than half a transit. Rows credited to ExoFOP repeat the TOI list and are not used.
    """
    ps = load_ps(ps_path)
    ps = ps[~ps.pl_refname.str.contains("ExoFOP", case=False, na=False)].copy()
    n = n_orbits(ps.pl_tranmid, ps.pl_orbper)
    ps["sig2030"] = sigma_t(ps.sig_t0, ps.sig_p, n)
    ps["t2030"] = ps.pl_tranmid + n * ps.pl_orbper
    rows = []
    groups = dict(tuple(ps.groupby("tid")))
    for i, r in t.iterrows():
        g = groups.get(r.tid)
        if g is None:
            continue
        whole = g
        g = g[(g.pl_orbper / r.pl_orbper - 1).abs() < 0.01]
        factor = 1.0
        if g.empty:  # the same transits published with another period
            g, factor = _multiple(whole, r, t[t.tid == r.tid].pl_orbper)
        if g.empty:
            continue
        b, half = g.loc[g.sig2030.idxmin()], r.half_duration_days
        good = g[g.sig2030 <= half]
        clash = any(_offset(x, b.t2030, b.pl_orbper) > half for x in good.t2030)
        k = np.round((r.pl_tranmid - b.pl_tranmid) / b.pl_orbper)
        err = np.sqrt(b.sig_t0**2 + (k * b.sig_p) ** 2 + r.sig_t0**2)
        clash |= _offset(r.pl_tranmid, b.pl_tranmid, b.pl_orbper) > 3 * err + half
        clash |= factor != 1
        rows.append((i, b.pl_name, re.sub("<[^>]+>", "", str(b.pl_refname)).strip(),
                     b.pl_orbper, b.pl_tranmid, b.t2030, b.sig2030, b.sig2030 / half,
                     bool(clash), bool((g.ttv_flag == 1).any()), factor, b.sig_p, b.sig_t0))
    m = pd.DataFrame(rows, columns=["i", "lit_name", "lit_reference", "lit_period", "lit_t0_bjd",
                                    "lit_t2030_bjd", "lit_sigma_t_days", "lit_loss_ratio",
                                    "lit_conflict", "lit_ttv", "lit_period_factor",
                                    "lit_period_err", "lit_t0_err"])
    return t.join(m.set_index("i"))


def usable(t):
    """Objects whose published ephemeris is good enough for 2030 and uncontested."""
    bad = t.lit_conflict.eq(True) | t.lit_ttv.eq(True)
    return (t.lit_loss_ratio <= 1) & ~bad


def summary(t):
    has = t.lit_loss_ratio.notna()
    return {"lost_with_published_ephemeris": int(has.sum()),
            "of_which_not_lost_when_published_used": int((t.lit_loss_ratio <= 1).sum()),
            "of_which_uncontested_and_without_ttv": int(usable(t).sum()),
            "published_values_in_conflict": int(
                ((t.lit_loss_ratio <= 1) & t.lit_conflict.eq(True)).sum()),
            "ttv_flag": int(t.lit_ttv.eq(True).sum())}
