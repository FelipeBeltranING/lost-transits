"""Propagate TOI ephemerides and classify them as kept or lost.

    sigma_T = sqrt(sigma_T0^2 + (N * sigma_P)^2)

The covariance between T0 and P is ignored because the TOI table does not publish it.
For a T0 placed at one end of the data the neglected term 2*N*cov(T0, P) is not zero, so
sigma_T is an approximation; see the report for its sign and size.
"""

import numpy as np
import pandas as pd

from .timesys import TARGET_BJD

KEEP = ("PC", "APC", "CP", "KP")
MAX_DURATION_FRACTION = 0.25  # of the period; wider "transits" are not physical transits


def load_toi(path):
    d = pd.read_csv(path, dtype={"toi": str})
    return d


def n_orbits(t0, period, target=TARGET_BJD):
    """Orbits from t0 to the first transit at or after the target date."""
    return np.ceil((target - np.asarray(t0, float)) / np.asarray(period, float))


def sigma_t(sig_t0, sig_p, n):
    return np.hypot(sig_t0, np.asarray(n, float) * sig_p)


def _sym(d, col):
    """Larger of the two one-sided errors; NaN if either is missing."""
    up, lo = d[f"{col}err1"], d[f"{col}err2"]
    return np.maximum(up.abs(), lo.abs()).where(up.notna() & lo.notna())


def quality(d):
    """Reasons that make a row unusable, and reasons that make it suspect.

    Unusable: sigma_T or the threshold cannot be computed. Nothing is imputed.
    Suspect: it can be computed, but an input is implausible.
    """
    p, t0, dur = d.pl_orbper, d.pl_tranmid, d.pl_trandurh
    ep, et, ed = _sym(d, "pl_orbper"), _sym(d, "pl_tranmid"), _sym(d, "pl_trandurh")
    lim = sum((d[f"{c}lim"].fillna(0) != 0) for c in ("pl_orbper", "pl_tranmid", "pl_trandurh"))
    unusable = {
        "period_missing": p.isna(), "period_nonpositive": p <= 0,
        "period_err_missing": p.notna() & ep.isna(), "period_err_zero": ep == 0,
        "t0_missing": t0.isna(), "t0_err_missing": t0.notna() & et.isna(), "t0_err_zero": et == 0,
        "duration_missing": dur.isna(), "duration_nonpositive": dur <= 0,
        "limit_flag": lim > 0,
    }
    suspect = {
        "duration_too_long_for_period": dur / 24 > MAX_DURATION_FRACTION * p,
        "duration_err_missing": dur.notna() & ed.isna(), "duration_err_zero": ed == 0,
        "duration_err_exceeds_value": ed > dur,
        "t0_err_exceeds_duration": et > dur / 24,
        "period_err_exceeds_1pct": ep > 0.01 * p,
        "t0_outside_tess_mission": (t0 < 2458324.5) | (t0 > 2461400.0),
    }

    def join(flags):
        f = pd.DataFrame(flags)
        return f.apply(lambda r: ";".join(f.columns[r.to_numpy(dtype=bool)]), axis=1)

    return join(unusable), join(suspect)


def propagate(d, target=TARGET_BJD):
    out = d[d.tfopwg_disp.isin(KEEP)].copy().reset_index(drop=True)
    out["unusable"], out["suspect"] = quality(out)
    ok = out.unusable == ""
    out["sig_p"], out["sig_t0"] = _sym(out, "pl_orbper"), _sym(out, "pl_tranmid")
    out["n_orbits"] = np.where(ok, n_orbits(out.pl_tranmid, out.pl_orbper, target), np.nan)
    out["sigma_t_days"] = sigma_t(out.sig_t0, out.sig_p, out.n_orbits)
    out["half_duration_days"] = out.pl_trandurh / 48
    out["loss_ratio"] = (out.sigma_t_days / out.half_duration_days).where(ok)
    out["group"] = np.select([~ok, out.suspect != ""], ["unusable", "suspect"], "clean")
    out["lost"] = ok & (out.loss_ratio > 1)
    # beyond half a period the predicted phase carries no information at all
    out["phase_unconstrained"] = ok & (out.sigma_t_days > out.pl_orbper / 2)
    return out


def summary(t):
    s = {"included": len(t), "groups": t.group.value_counts().to_dict()}
    s["lost_clean"] = int((t.lost & (t.group == "clean")).sum())
    s["lost_suspect"] = int((t.lost & (t.group == "suspect")).sum())
    s["phase_unconstrained_clean"] = int((t.phase_unconstrained & (t.group == "clean")).sum())
    s["by_disposition_clean"] = {
        k: {"lost": int(g.lost.sum()), "total": len(g)}
        for k, g in t[t.group == "clean"].groupby("tfopwg_disp")
    }
    for col in ("unusable", "suspect"):
        s[f"{col}_reasons"] = t[col][t[col] != ""].str.split(";").explode().value_counts().to_dict()
    return s
