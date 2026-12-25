"""Transit fit: batman model, local linear baselines marginalised analytically, emcee sampler.

Parameters: tc (at an epoch near the centre of the data, so tc and P are nearly uncorrelated),
P, k = Rp/Rs, b, log T14, q1, q2 (Kipping limb-darkening parameters). a/Rs follows from T14, so
no stellar density is assumed. Orbits are circular; for timing, eccentricity only rescales a/Rs.
"""

import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2dist

from .timesys import TARGET_BJD, bjd_to_btjd, btjd_to_bjd

NAMES = ("tc", "period", "k", "b", "logdur", "q1", "q2")


def shape(k, b, dur, period, q1, q2, x):
    """Instantaneous transit model at times x [d] from mid-transit."""
    import batman
    s2 = np.sin(np.pi * dur / period) ** 2
    a = np.sqrt(((1 + k) ** 2 - b**2) / s2 + b**2)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.ecc, p.w = 0.0, period, k, a, 0.0, 90.0
    p.inc = np.degrees(np.arccos(b / a))
    p.limb_dark = "quadratic"
    r = np.sqrt(q1)
    p.u = [2 * r * q2, r * (1 - 2 * q2)]
    return batman.TransitModel(p, x).light_curve(p)


class TransitFit:
    def __init__(self, data, seed, dur, others=(), max_points=20000):
        """data: arrays from lightcurves.get; seed: dict with period and t0 [BTJD]."""
        from .recover import bin_time, mask_other_planets, prepare
        self.dur0, self.period0 = dur, seed["period"]
        t, f = data["time"], data["flux"].astype(float)
        s, exp = data["sector"].astype(int), data["exptime"] / 86400
        pt, _, psig, ps = prepare(data, dur, others)
        cad = np.median(np.diff(pt))
        white = {q: float(np.median(psig[ps == q])) for q in np.unique(ps)}  # per ~cad, with beta

        n = np.round((t - seed["t0"]) / self.period0)
        self.half = min(1.5 * dur, 0.45 * self.period0)
        ok = np.abs(t - seed["t0"] - n * self.period0) < self.half
        ok &= ~mask_other_planets(t, others) & np.isin(s, list(white))
        t, f, s, exp = t[ok], f[ok], s[ok], exp[ok]
        width = dur / 12
        while True:
            fine = exp < width / 1.5
            parts = []
            if fine.any():
                bt, bf, bn, bs = bin_time(t[fine], f[fine], s[fine], width)
                parts.append((bt, bf, bn * np.median(exp[fine]), bs, np.full(len(bt), width)))
            if (~fine).any():
                parts.append((t[~fine], f[~fine], exp[~fine], s[~fine], exp[~fine]))
            t1, f1, cover, s1, e1 = (np.concatenate(z) for z in zip(*parts, strict=True))
            if len(t1) <= max_points or width > dur / 6:
                break
            width *= 1.2
        sig = np.array([white[q] for q in s1]) * np.sqrt(cad / np.maximum(cover, 1e-6))
        epoch = np.round((t1 - seed["t0"]) / self.period0).astype(int)
        order = np.lexsort((t1, epoch, s1))
        t1, f1, sig, s1, e1, epoch = (z[order] for z in (t1, f1, sig, s1, e1, epoch))
        # one window per (sector, epoch); keep those with enough points in and around transit
        start = np.flatnonzero(np.r_[True, (np.diff(epoch) != 0) | (np.diff(s1) != 0)])
        size = np.diff(np.r_[start, len(t1)])
        dt = np.abs(t1 - seed["t0"] - epoch * self.period0)
        inside = np.add.reduceat((dt < dur / 2).astype(int), start)
        good = np.repeat((size >= 6) & (inside >= 1) & (size - inside >= 3), size)
        self.t, f1, self.sig, self.sector, self.exp, epoch = (
            z[good] for z in (t1, f1, sig, s1, e1, epoch))
        if len(self.t) < 20:
            raise ValueError("no usable transit window in the data")
        self.start = np.flatnonzero(
            np.r_[True, (np.diff(epoch) != 0) | (np.diff(self.sector) != 0)])
        self.size = np.diff(np.r_[self.start, len(self.t)])
        med = np.array([np.median(z) for z in np.split(f1, self.start[1:])])
        self.f = f1 / np.repeat(med, self.size)
        # clip only upward or gross downward outliers so transits are untouched
        self._setup_weights()
        # reference epoch: weighted centre of the data
        self.n0 = int(np.round(np.average(epoch, weights=1 / self.sig**2)))
        self.n = epoch - self.n0
        self.tc0 = seed["t0"] + self.n0 * self.period0
        self.x = np.linspace(-1.25 * self.half - 0.02, 1.25 * self.half + 0.02, 801)
        self.dx = self.x[1] - self.x[0]
        self.n_transits = len(np.unique(epoch))
        self.n_sectors = len(np.unique(self.sector))
        self._limits(dur)

    def _limits(self, dur):
        span = max(np.abs(self.n).max(), 1)
        self.lo = np.array([self.tc0 - dur, self.period0 - dur / span, 1e-4, 0.0,
                            np.log(dur / 5), 0.0, 0.0])
        self.hi = np.array([self.tc0 + dur, self.period0 + dur / span, 0.5, 1.0,
                            np.log(min(3 * dur, 0.45 * self.period0)), 1.0, 1.0])

    def _setup_weights(self):
        self.w = 1 / self.sig**2
        tm = np.repeat(np.add.reduceat(self.t, self.start) / self.size, self.size)
        self.z = self.t - tm
        r = np.add.reduceat
        a, b, c = (r(self.w * self.z**i, self.start) for i in range(3))
        det = a * c - b * b
        det = np.where(det > 1e-12 * a * c, det, np.inf)
        self.inv = (a, b, c, det)

    def model(self, p, tc=None):
        tc_, per, k, b, ld, q1, q2 = p
        tc = tc_ if tc is None else tc
        m = shape(k, b, np.exp(ld), per, q1, q2, self.x)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (m[1:] + m[:-1])) * self.dx])
        d = self.t - tc - self.n * per
        # exposure (or bin) average of the model
        return (np.interp(d + self.exp / 2, self.x, cum)
                - np.interp(d - self.exp / 2, self.x, cum)) / self.exp

    def chi2_windows(self, model):
        """Chi-square of each window after its best constant plus slope baseline."""
        r = self.f - model
        s, add = self.start, np.add.reduceat
        a, b, c, det = self.inv
        g0, g1 = add(self.w * r, s), add(self.w * r * self.z, s)
        # where only a constant is constrained, det is inf and the slope drops out
        gain = np.where(np.isinf(det), g0**2 / a, (c * g0**2 - 2 * b * g0 * g1 + a * g1**2) / det)
        return add(self.w * r * r, s) - gain

    def logp(self, p):
        if np.any(p <= self.lo) or np.any(p >= self.hi) or p[3] >= 1 + p[2]:
            return -np.inf
        if np.exp(p[4]) > 0.45 * p[1]:
            return -np.inf
        c = self.chi2_windows(self.model(p)).sum()
        return -0.5 * c if np.isfinite(c) else -np.inf

    def optimise(self, depth):
        k0 = np.clip(np.sqrt(max(depth, 1e-5)), 5e-3, 0.3)
        scale = np.array([self.dur0 / 10, self.dur0 / 10 / max(np.abs(self.n).max(), 1),
                          k0 / 5, 0.2, 0.15, 0.1, 0.1])
        best = None
        for dt in (-0.3, 0.0, 0.3):
            for b in (0.2, 0.7):
                p0 = np.array([self.tc0 + dt * self.dur0, self.period0, k0, b,
                               np.log(self.dur0), 0.3, 0.35])
                r = minimize(lambda u, p0=p0: min(-self.logp(p0 + u * scale), 1e30), np.zeros(7),
                             method="Nelder-Mead",
                             options={"maxiter": 2500, "xatol": 1e-3, "fatol": 1e-2,
                                      "initial_simplex": np.vstack([np.zeros(7), np.eye(7)])})
                if best is None or r.fun < best[1]:
                    best = (p0 + r.x * scale, r.fun)
        return best[0]

    def sample(self, p, rng, walkers=28, block=1000, max_steps=20000, n_tau=50):
        """Two independent ensembles, extended until both exceed n_tau autocorrelation times."""
        import emcee
        span = max(np.abs(self.n).max(), 1)
        s = np.array([self.dur0 / 200, self.dur0 / 200 / span, 0.01 * p[2], 0.03, 0.01, 0.03, 0.03])
        lo, hi = self.lo + 1e-9 * (self.hi - self.lo), self.hi - 1e-9 * (self.hi - self.lo)
        runs = []
        for _ in range(2):
            x0 = np.clip(p + s * rng.normal(size=(walkers, 7)), lo + 1e-3 * s, hi - 1e-3 * s)
            for i in np.flatnonzero([not np.isfinite(self.logp(q)) for q in x0]):
                while not np.isfinite(self.logp(x0[i])):
                    x0[i] = np.clip(p + 0.3 * s * rng.normal(size=7), lo + 1e-3 * s, hi - 1e-3 * s)
            sm = emcee.EnsembleSampler(walkers, 7, self.logp, moves=[
                (emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)])
            sm._random.seed(int(rng.integers(2**31)))
            runs.append([sm, x0])
        steps = 0
        while steps < max_steps:  # both ensembles grow together until both are long enough
            for r in runs:
                r[1] = r[0].run_mcmc(r[1], block)
            steps += block
            tau = np.max([r[0].get_autocorr_time(tol=0) for r in runs], axis=0)
            if np.all(np.isfinite(tau)) and steps > n_tau * tau.max():
                break
        chains = [r[0] for r in runs]
        burn = int(max(0.25 * steps, min(5 * np.nanmax(tau), 0.5 * steps)))
        x = [c.get_chain()[burn:steps] for c in chains]
        # split R-hat between the two independent ensembles and their halves
        h = len(x[0]) // 2
        parts = np.array([q.reshape(-1, 7) for c in x for q in (c[:h], c[h:2 * h])])
        w = parts.var(axis=1, ddof=1).mean(axis=0)
        rhat = np.sqrt(1 + parts.mean(axis=1).var(axis=0, ddof=1) / w)
        info = {"steps": int(steps), "tau_max": float(np.nanmax(tau)),
                "tau_timing": float(np.nanmax(tau[:2])), "rhat_max": float(rhat.max()),
                "rhat_timing": float(rhat[:2].max()),
                "acceptance": float(np.mean([c.acceptance_fraction.mean() for c in chains])),
                "ess_timing": float(2 * walkers * (steps - burn) / np.nanmax(tau[:2]))}
        info["converged"] = bool(steps > n_tau * info["tau_max"] and info["rhat_max"] < 1.05
                                 and 0.1 < info["acceptance"] < 0.8)
        return np.concatenate([q.reshape(-1, 7) for q in x]), info

    def timing_by_sector(self, p):
        """Offset of each sector from the linear ephemeris, with the shape held fixed."""
        half = np.exp(p[4]) * 0.75
        flat = self.chi2_windows(np.ones(len(self.t)))
        sec = self.sector[self.start]

        def scan(grid, pick):
            return np.array([self.chi2_windows(self.model(p, p[0] + g))[pick].sum() for g in grid])

        out = []
        for s in np.unique(sec):
            pick = sec == s
            grid = np.linspace(-half, half, 81)
            y = scan(grid, pick)
            best, edge = y.min(), int(np.argmin(y)) in (0, len(grid) - 1)
            for _ in range(3):  # zoom until the one-sigma interval is resolved
                j, step = int(np.argmin(y)), grid[1] - grid[0]
                near = grid[y < y[j] + 1]
                width = max(near.max() - near.min(), step)
                if width > 15 * step:
                    break
                grid = np.linspace(grid[j] - 2 * width, grid[j] + 2 * width, 81)
                y = scan(grid, pick)
                best = min(best, y.min())
            j = int(np.argmin(y))
            near = grid[y < y[j] + 1]
            out.append({"sector": int(s), "epoch": float(self.n[self.start][pick].mean()),
                        "oc": float(grid[j]),
                        "err": float(max((near.max() - near.min()) / 2, grid[1] - grid[0])),
                        "snr": float(np.sqrt(max(flat[pick].sum() - best, 0))), "edge": bool(edge)})
        return out


def rephase_chi2(oc):
    """Chi-square of the per-sector offsets around their best straight line."""
    u = [o for o in oc if o["snr"] > 5 and not o["edge"]]
    if len(u) < 3:
        return None
    e, y, s = (np.array([o[k] for o in u]) for k in ("epoch", "oc", "err"))
    a = np.vstack([np.ones_like(e), e]).T / s[:, None]
    r = y / s - a @ np.linalg.lstsq(a, y / s, rcond=None)[0]
    c, dof = float(r @ r), len(u) - 2
    return {"chi2": c, "dof": dof, "p": float(chi2dist.sf(c, dof))}


def run(data, seed, dur, depth, others=(), rng=None):
    """Fit one planet. Returns (summary dict, posterior samples, fit object, best point)."""
    rng = rng or np.random.default_rng(1)
    fit = TransitFit(data, seed, dur, others)
    p = fit.optimise(depth)
    x, info = fit.sample(p, rng)
    med, sd = np.median(x, axis=0), x.std(axis=0, ddof=1)
    c = fit.chi2_windows(fit.model(p))
    null = fit.chi2_windows(np.ones(len(fit.t)))
    dof = len(fit.t) - 2 * len(fit.start) - 7
    oc = fit.timing_by_sector(p)
    lin = rephase_chi2(oc)
    n30 = np.ceil((bjd_to_btjd(TARGET_BJD) - med[0]) / med[1])
    t30 = x[:, 0] + n30 * x[:, 1]
    inflate = 1.0
    if lin and lin["p"] < 0.01:  # sectors disagree with a line by more than their errors
        inflate = float(np.sqrt(lin["chi2"] / lin["dof"]))
    out = {
        "period": float(med[1]), "period_err": float(sd[1] * inflate),
        "t0_bjd": float(btjd_to_bjd(med[0])), "t0_err": float(sd[0] * inflate),
        "cov_t0_period": float(np.cov(x[:, 0], x[:, 1])[0, 1] * inflate**2),
        "rp_rs": float(med[2]), "rp_rs_err": float(sd[2]), "b": float(med[3]),
        "duration_h": float(np.exp(med[4]) * 24),
        "duration_err_h": float(np.exp(x[:, 4]).std() * 24),
        "t2030_bjd": float(btjd_to_bjd(np.median(t30))),
        "sigma_t2030": float(t30.std(ddof=1) * inflate), "error_inflation": inflate,
        "fit_snr": float(np.sqrt(max(null.sum() - c.sum(), 0))),
        "chi2_red": float(c.sum() / dof), "n_points": len(fit.t),
        "n_transits": fit.n_transits, "n_sectors": fit.n_sectors,
        "linearity": lin, "sector_oc": oc, **info,
    }
    out["loss_ratio_new"] = out["sigma_t2030"] / (out["duration_h"] / 48)
    return out, x, fit, p
