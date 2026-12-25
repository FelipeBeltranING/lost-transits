"""Find the transit again: a box search over the period and epoch allowed by the catalogue.

The catalogue period may be off by many sigma_P, so sectors years apart cannot be folded
directly. The search folds all sectors on a period grid around the catalogue value and scans
every phase. A match counts only if its epoch agrees with the catalogue T0.
"""

import numpy as np
from scipy.ndimage import median_filter

MIN_SNR = 7.0
MAX_DEPTH_FACTOR = 2.5  # dips deeper than this times the catalogue depth are artefacts
MIN_DELTA_CHI2 = 25.0  # best period must beat the next separate one by this much


def bin_time(t, f, sector, width):
    """Average within `width` days, never across sectors. Returns t, f, n, sector."""
    key = np.floor((t - t[0]) / width).astype(np.int64) + sector.astype(np.int64) * 10_000_000
    _, idx, n = np.unique(key, return_inverse=True, return_counts=True)
    return (np.bincount(idx, t) / n, np.bincount(idx, f) / n, n,
            np.round(np.bincount(idx, sector) / n).astype(int))


def flatten(t, f, sector, dur):
    """Divide by a running median three durations wide (at least 0.5 d), per segment."""
    out = np.full(len(f), np.nan)
    for s in np.unique(sector):
        i = np.flatnonzero(sector == s)
        for seg in np.split(i, np.flatnonzero(np.diff(t[i]) > 0.4) + 1):
            if len(seg) < 10:
                continue
            k = int(max(3 * dur, 0.5) / np.median(np.diff(t[seg]))) | 1
            out[seg] = f[seg] / median_filter(f[seg], size=min(k, 2 * len(seg) - 1), mode="nearest")
    return out


def noise(flat, sector, n_per_dur):
    """Robust white scatter and red-noise factor beta per sector.

    beta compares the scatter of averages over one duration with the white expectation.
    """
    sig, beta = np.empty(len(flat)), np.empty(len(flat))
    m = max(int(round(n_per_dur)), 1)
    for s in np.unique(sector):
        i = sector == s
        r = flat[i] - np.nanmedian(flat[i])
        w = 1.4826 * np.nanmedian(np.abs(r))
        k = len(r) // m
        b = 1.0
        if m > 1 and k > 10:
            avg = r[: k * m].reshape(k, m).mean(axis=1)
            b = 1.4826 * np.median(np.abs(avg - np.median(avg))) / (w / np.sqrt(m))
        sig[i], beta[i] = w, np.clip(b, 1.0, 5.0)
    return sig, beta


def mask_other_planets(t, others):
    """True where another TOI of the same star is in transit (if its phase is still known)."""
    bad = np.zeros(len(t), bool)
    for o in others:
        n = np.round((t - o["t0"]) / o["period"])
        if np.nanmax(np.hypot(o["sig_t0"], n * o["sig_p"])) > o["dur"]:
            continue
        bad |= np.abs(t - o["t0"] - n * o["period"]) < 0.75 * o["dur"]
    return bad


def prepare(data, dur, others=(), depth=None):
    """Bin, flatten, clip outliers and estimate the noise.

    With the catalogue depth given, dips far deeper than it (scattered light, pointing
    jitter, eclipses of other stars) are clipped too; they would otherwise win the search.
    """
    width = min(dur / 8, 0.02)
    t, f, n, s = bin_time(data["time"], data["flux"].astype(float), data["sector"], width)
    keep = ~mask_other_planets(t, others)
    t, f, s = t[keep], f[keep], s[keep]
    flat = flatten(t, f, s, dur)
    ok = np.isfinite(flat)
    t, flat, s = t[ok], flat[ok], s[ok]
    cad = np.median(np.diff(t))
    sig, beta = noise(flat, s, dur / cad)
    ok = (flat - 1 < 4 * sig) & (sig > 0) & (flat > 0)
    if depth is not None:
        ok &= flat - 1 > -(MAX_DEPTH_FACTOR * depth + 5 * sig)
    return t[ok], flat[ok], (sig * beta)[ok], s[ok]


def _scan(t, y, w, t0, period, dur):
    """Signal-to-noise of the best box at each phase for one period. Returns snr, phase [d]."""
    nb = max(int(np.ceil(period / (dur / 8))), 16)
    step = period / nb
    b = (((t - t0) % period) / step).astype(int) % nb
    sw = np.bincount(b, w, nb)
    sy = np.bincount(b, w * y, nb)
    k = max(int(round(dur / step)), 1)

    def roll(x):
        c = np.cumsum(np.concatenate([[0.0], x, x[:k]]))
        return c[k: k + nb] - c[:nb]
    cw = roll(sw)
    with np.errstate(divide="ignore", invalid="ignore"):
        snr = np.where(cw > 0, roll(sy) / np.sqrt(cw), 0.0)
    return snr, (np.arange(nb) + k / 2) * step


def search(t, flat, sig, t0, period, sig_t0, sig_p, dur, n_sigma=8.0, max_periods=60000):
    y, w = 1 - flat, 1 / sig**2
    y = y - np.sum(w * y) / np.sum(w)
    n_far = max(np.max(np.abs(t - t0)) / period, 1.0)
    step = dur / 8 / n_far
    half = max(n_sigma * sig_p, 4 * step)
    # a wider range than half an orbit of drift per TESS revisit only adds aliases
    half = min(half, 0.02 * period, step * max_periods / 2)
    grid = period + np.arange(-np.ceil(half / step), np.ceil(half / step) + 1) * step
    tol = max(5 * sig_t0, dur)
    best, any_phase = np.zeros(len(grid)), np.zeros(len(grid))
    at = np.zeros(len(grid))
    for i, p in enumerate(grid):
        snr, ph = _scan(t, y, w, t0, p, dur)
        off = (ph + p / 2) % p - p / 2
        near = np.abs(off) <= tol
        any_phase[i] = snr.max()
        if near.any():
            j = np.flatnonzero(near)[np.argmax(snr[near])]
            best[i], at[i] = snr[j], off[j]
    k = int(np.argmax(best))
    apart = np.abs(grid - grid[k]) * n_far > 1.5 * dur
    second = best[apart].max() if apart.any() else 0.0
    # box SNR squared is the chi-square gain over a flat line
    return {"period": float(grid[k]), "t0": float(t0 + at[k]), "snr": float(best[k]),
            "snr_any_phase": float(any_phase.max()), "snr_second_period": float(second),
            "delta_chi2_second": float(best[k] ** 2 - max(second, 0) ** 2),
            "at_grid_edge": bool(len(grid) > 9 and min(k, len(grid) - 1 - k) < 3),
            "n_periods": len(grid), "period_half_range": float(half),
            "second_period": float(grid[apart][np.argmax(best[apart])]) if apart.any() else None}
