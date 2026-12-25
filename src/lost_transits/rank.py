"""Priority ranking of lost TOIs, and how much it depends on the weights.

Each component maps to [0, 1] on a fixed scale, so a score does not change when other
objects enter or leave the table:

urgency     log of sigma_T / (duration/2): 0 at the threshold, 1 at 30 times the threshold.
radius      1 at or below 2 R_Earth, 0 at or above 16 R_Earth (log scale). Small planets are
            the rarer and scientifically scarcer part of the TOI list.
brightness  1 at Tmag 7, 0 at Tmag 14: decides which facilities can recover the transit.
depth       0 at 200 ppm, 1 at 10 000 ppm (log scale): detectability of a single transit.

Radius and depth pull in opposite directions on purpose: one is value, the other is cost.
Objects missing a component are not imputed; they are returned unranked.
"""

import numpy as np
import pandas as pd

WEIGHTS = {"urgency": 0.40, "radius": 0.25, "brightness": 0.20, "depth": 0.15}
MAX_PLAUSIBLE_RADIUS = 30.0  # R_Earth; larger is not a planet


def _ramp(x, zero, one):
    return np.clip((x - zero) / (one - zero), 0, 1)


def components(t):
    return pd.DataFrame({
        "urgency": _ramp(np.log10(t.loss_ratio), 0, np.log10(30)),
        "radius": _ramp(np.log10(t.pl_rade), np.log10(16), np.log10(2)),
        "brightness": _ramp(t.st_tmag, 14, 7),
        "depth": _ramp(np.log10(t.pl_trandep), np.log10(200), 4),
    }, index=t.index)


def score(comp, weights=WEIGHTS):
    w = pd.Series(weights, dtype=float)
    if (w < 0).any() or w.sum() <= 0:
        raise ValueError("weights must be non-negative and not all zero")
    return comp[w.index].mul(w / w.sum()).sum(axis=1, skipna=False)


def rank(t, weights=WEIGHTS):
    """Return (ranked, unranked) for the clean lost objects."""
    lost = t[t.lost & (t.group == "clean")].copy()
    comp = components(lost)
    why = pd.Series("", index=lost.index)
    why[lost.pl_rade > MAX_PLAUSIBLE_RADIUS] = "radius_implausible"
    for c in comp:
        why[comp[c].isna()] = c + "_missing"
    lost = lost.join(comp.add_prefix("s_"))
    lost["score"] = score(comp, weights)
    good = lost[why == ""].sort_values(["score", "toi"], ascending=[False, True])
    good.insert(0, "rank", np.arange(1, len(good) + 1))
    return good, lost[why != ""].assign(unranked_reason=why[why != ""])


def sensitivity(ranked, n=5000, top=100, concentration=20.0, seed=1):
    """Recompute the ranking under other weights and compare with the baseline."""
    comp = ranked[[f"s_{k}" for k in WEIGHTS]].rename(columns=lambda c: c[2:])
    base = score(comp)
    top0 = set(base.nlargest(top).index)

    def compare(weights, c=comp):
        s = score(c, weights)
        return {"spearman": float(base.corr(s, method="spearman")),
                "top_overlap": len(top0 & set(s.nlargest(top).index)) / top}

    named = {}
    for k in WEIGHTS:
        for f in (0.5, 1.5):
            named[f"{k} x{f}"] = compare({**WEIGHTS, k: WEIGHTS[k] * f})
        named[f"without {k}"] = compare({**WEIGHTS, k: 0.0})
    named["equal weights"] = compare(dict.fromkeys(WEIGHTS, 1.0))
    named["large planets preferred"] = compare(WEIGHTS, comp.assign(radius=1 - comp.radius))

    rng = np.random.default_rng(seed)
    draws = rng.dirichlet(np.array(list(WEIGHTS.values())) * concentration, n)
    x = comp.to_numpy() @ draws.T
    order = np.argsort(-x, axis=0)[:top]
    count = np.bincount(order.ravel(), minlength=len(comp))
    base_pos = np.flatnonzero(comp.index.isin(top0))
    overlap = np.isin(order, base_pos).mean(axis=0)
    return {"named": named,
            "random": {"n": n, "top": top, "concentration": concentration,
                       "weight_sd": dict(zip(WEIGHTS, draws.std(axis=0).round(3).tolist(),
                                             strict=True)),
                       "overlap_p5_p50_p95": np.percentile(overlap, [5, 50, 95]).tolist()},
            "top_frequency": pd.Series(count / n, index=comp.index)}
