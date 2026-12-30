"""Transit fit: batman model, local linear baselines marginalised analytically, emcee sampler.

Parameters: tc (at an epoch near the centre of the data, so tc and P are nearly uncorrelated),
P, k = Rp/Rs, b, log T14, q1, q2 (Kipping limb-darkening parameters). a/Rs follows from T14, so
no stellar density is assumed. Orbits are circular; for timing, eccentricity only rescales a/Rs.
"""

import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2dist

from .timesys import TARGET_BJD, bjd_to_btjd, btjd_to_bjd

MIN_SECTOR_SNR = 4.0  # below this a per-sector time is not Gaussian and is ignored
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
    """Likelihood of one planet, fast enough for long chains.

    Transits are grouped (by sector, and finely enough that a change of P allowed by the prior
    cannot smear a group). In each group the model enters only through its values mu on a phase
    grid, so with every per-transit baseline (constant + slope) marginalised analytically

        chi2 = c - 2 mu.g + mu.H.mu

    and c, g, H are computed once. The cost no longer depends on the number of cadences.
    """

    NODES_PER_DURATION = 20
    HALF_GRID = 260

    def __init__(self, data, seed, dur, others=(), depth=None, skip=()):
        """data: arrays from lightcurves.get; seed: dict with period and t0 [BTJD].

        skip: (sector, epoch) pairs of windows rejected by `bad_windows`.
        """
        import batman

        from .recover import MAX_DEPTH_FACTOR, mask_other_planets, prepare
        self.dur0, self.period0 = dur, seed["period"]
        t, f = data["time"], data["flux"].astype(float)
        s, exp = data["sector"].astype(int), data["exptime"].astype(float) / 86400
        pt, _, psig, ps = prepare(data, dur, others, depth)
        cad = np.median(np.diff(pt))
        white = {q: float(np.median(psig[ps == q])) for q in np.unique(ps)}  # includes beta

        epoch = np.round((t - seed["t0"]) / self.period0).astype(int)
        x = t - seed["t0"] - epoch * self.period0
        self.half = min(1.5 * dur, 0.45 * self.period0)
        ok = (np.abs(x) < self.half) & ~mask_other_planets(t, others) & np.isin(s, list(white))
        if not ok.any():
            raise ValueError("no usable transit window in the data")
        x, f, s, exp, epoch = (z[ok] for z in (x, f, s, exp, epoch))
        order = np.lexsort((x, epoch, s))
        x, f, s, exp, epoch = (z[order] for z in (x, f, s, exp, epoch))
        w = 1 / (np.array([white[q] for q in s]) ** 2 * cad / exp)

        cut = np.flatnonzero((np.diff(epoch) != 0) | (np.diff(s) != 0)) + 1
        skip, windows = set(skip), []
        for i in np.split(np.arange(len(x)), cut):
            if (int(s[i[0]]), int(epoch[i[0]])) in skip:
                continue
            r, err = f[i] / np.median(f[i]) - 1, 1 / np.sqrt(w[i])
            low = np.inf if depth is None else MAX_DEPTH_FACTOR * depth
            i = i[(r < 5 * err) & (r > -(low + 5 * err))]
            inside = np.abs(x[i]) < dur / 2
            # demand real coverage of the transit and of its surroundings
            if (exp[i][inside].sum() > 0.15 * dur and exp[i][~inside].sum() > 0.25 * dur
                    and inside.sum() >= 1 and (~inside).sum() >= 3):
                windows.append(i)
        if not windows:
            raise ValueError("no usable transit window in the data")
        # kept for the per-window checks
        self._win = [(int(s[i[0]]), int(epoch[i[0]]), x[i], f[i] / np.median(f[i]), w[i],
                      float(np.median(exp[i]))) for i in windows]
        ep = np.array([epoch[i[0]] for i in windows])
        sec = np.array([s[i[0]] for i in windows])
        weight = np.array([w[i].sum() for i in windows])
        self.n0 = int(np.round(np.average(ep, weights=weight)))
        self.tc0 = seed["t0"] + self.n0 * self.period0
        ep = ep - self.n0
        self.span = max(np.abs(ep).max(), 1)
        self.n_points, self.n_windows = sum(map(len, windows)), len(windows)
        self.n_transits, self.n_sectors = len(np.unique(ep)), len(np.unique(sec))

        per_group = max(self.span // 40, 1)
        label = sec.astype(np.int64) * 10**7 + (ep - ep.min()) // per_group
        _, gid = np.unique(label, return_inverse=True)
        k = int(np.ceil(self.half / dur * self.NODES_PER_DURATION)) * 2 + 1
        self.nodes = np.linspace(-self.half, self.half, k)
        g = gid.max() + 1
        self.c, self.flat, self.n = np.zeros(g), np.zeros(g), np.zeros(g)
        self.g, self.H = np.zeros((g, k)), np.zeros((g, k, k))
        self.exp, self.sector, tot = np.zeros(g), np.zeros(g, int), np.zeros(g)
        step = self.nodes[1] - self.nodes[0]
        for i, e, q, wt, sc in zip(windows, ep, gid, weight, sec, strict=True):
            u = np.clip((x[i] + self.half) / step, 0, k - 1 - 1e-9)
            j = u.astype(int)
            m = np.zeros((len(i), k))
            m[np.arange(len(i)), j] = 1 - (u - j)
            m[np.arange(len(i)), j + 1] = u - j
            y = f[i] / np.median(f[i])
            sw = np.sqrt(w[i])
            base, _ = np.linalg.qr(np.vstack([sw, sw * x[i]]).T)
            wm, wy = m * sw[:, None], y * sw
            wm = wm - base @ (base.T @ wm)
            wy = wy - base @ (base.T @ wy)
            self.H[q] += wm.T @ wm
            self.g[q] += wm.T @ wy
            self.c[q] += wy @ wy
            self.flat[q] += wy @ wy  # a constant model is absorbed by the baseline
            self.n[q] += e * wt
            tot[q] += wt
            self.exp[q], self.sector[q] = np.median(exp[i]), sc
        self.n /= tot

        self.xg = np.linspace(0, 2.6 * dur + self.exp.max(), self.HALF_GRID)
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, self.period0, 0.05, 10.0, 89.0, 0.0, 90.0
        p.limb_dark, p.u = "quadratic", [0.3, 0.2]
        self._bp, self._bm = p, batman.TransitModel(p, self.xg)
        self.lo = np.array([self.tc0 - dur, self.period0 - dur / self.span, 1e-4, 0.0,
                            np.log(dur / 5), 0.0, 0.0])
        self.hi = np.array([self.tc0 + dur, self.period0 + dur / self.span, 0.5, 1.0,
                            np.log(min(3 * dur, 0.45 * self.period0)), 1.0, 1.0])

    def _integral(self, q):
        """Running integral of the model from mid-transit, for each parameter vector."""
        p, out = self._bp, np.empty((len(q), len(self.xg)))
        dx = self.xg[1]
        for i, (_, per, k, b, ld, q1, q2) in enumerate(q):
            s2 = np.sin(np.pi * np.exp(ld) / per) ** 2
            p.per, p.rp = per, k
            p.a = np.sqrt(((1 + k) ** 2 - b * b) / s2 + b * b)
            p.inc = np.degrees(np.arccos(b / p.a))
            r = np.sqrt(q1)
            p.u = [2 * r * q2, r * (1 - 2 * q2)]
            m = self._bm.light_curve(p)
            out[i, 0] = 0.0
            np.cumsum(0.5 * dx * (m[1:] + m[:-1]), out=out[i, 1:])
        return out

    def model(self, q, tc=None):
        """Exposure-averaged model at the phase nodes; shape (vectors, groups, nodes)."""
        q = np.atleast_2d(q)
        cum, dx, last = self._integral(q), self.xg[1], len(self.xg) - 2
        tc = q[:, 0] if tc is None else tc
        shift = (tc - self.tc0)[:, None] + self.n * (q[:, 1] - self.period0)[:, None]
        d = self.nodes - shift[:, :, None]
        half = self.exp[:, None] / 2
        row = (np.arange(len(q)) * cum.shape[1])[:, None, None]
        flat = cum.ravel()

        def at(z):
            u = np.abs(z) / dx
            j = np.minimum(u.astype(np.int32), last)
            u -= j
            j = j + row
            v = flat.take(j)
            v += u * (flat.take(j + 1) - v)
            return np.copysign(v, z, out=v)
        out = at(d + half)
        out -= at(d - half)
        out /= 2 * half
        return out

    def chi2_groups(self, q, tc=None):
        mu = self.model(q, tc)
        hm = np.matmul(mu.transpose(1, 0, 2), self.H).transpose(1, 0, 2)
        return self.c - 2 * (mu * self.g).sum(-1) + (mu * hm).sum(-1)

    def logp(self, q):
        """Log posterior (flat priors inside the limits) for one vector or a stack of them."""
        x = np.atleast_2d(q)
        ok = np.all((x > self.lo) & (x < self.hi), axis=1) & (x[:, 3] < 1 + x[:, 2])
        ok &= np.exp(x[:, 4]) < 0.45 * x[:, 1]
        out = np.full(len(x), -np.inf)
        if ok.any():
            v = -0.5 * self.chi2_groups(x[ok]).sum(axis=1)
            out[ok] = np.where(np.isfinite(v), v, -np.inf)
        return out if np.ndim(q) == 2 else float(out[0])

    def windows(self, p):
        """Amplitude (1 = the common model), its error and the reduced chi-square per window."""
        cum = self._integral(np.atleast_2d(p))[0]
        rows = []
        for sec, ep, x, y, w, e in self._win:
            d = x - (p[0] - self.tc0) - (ep - self.n0) * (p[1] - self.period0)
            m = (np.sign(d + e / 2) * np.interp(np.abs(d + e / 2), self.xg, cum)
                 - np.sign(d - e / 2) * np.interp(np.abs(d - e / 2), self.xg, cum)) / e
            sw = np.sqrt(w)
            base, _ = np.linalg.qr(np.vstack([sw, sw * x]).T)
            a, b = (m - 1) * sw, y * sw
            a, b = a - base @ (base.T @ a), b - base @ (base.T @ b)
            aa = a @ a
            amp = a @ b / aa if aa > 0 else 0.0
            c = b @ b - 2 * amp * (a @ b) + amp**2 * aa
            rows.append((sec, ep, amp, 1 / np.sqrt(aa) if aa > 0 else np.inf,
                         c / max(len(x) - 3, 1)))
        a = np.array(rows)
        return {"key": [(int(r[0]), int(r[1])) for r in rows], "amp": a[:, 2], "err": a[:, 3],
                "chi2_red": a[:, 4]}

    def bad_windows(self, p):
        """Windows that do not look like this transit: poor fit, or an outlying amplitude."""
        v = self.windows(p)
        ok = v["err"] < np.inf
        typical = np.median(v["chi2_red"])
        good = np.minimum(1 / v["err"][ok] ** 2, 50.0)  # weights capped: no window dominates
        centre = _weighted_median(v["amp"][ok], good) if ok.any() else 1.0
        spread = np.hypot(v["err"], 0.15 * abs(centre))
        bad = (v["chi2_red"] > max(3 * typical, 2.5)) | (np.abs(v["amp"] - centre) > 5 * spread)
        return [k for k, b in zip(v["key"], bad, strict=True) if b]

    def consistency(self, p):
        """Is the signal shared by the transits? Leave-one-out SNR and depth agreement."""
        v = self.windows(p)
        w = np.where(np.isfinite(v["err"]), 1 / v["err"] ** 2, 0.0)
        z = v["amp"] * np.sqrt(w)  # SNR of each window
        j = int(np.argmax(z))
        rest = np.arange(len(z)) != j
        loo = (v["amp"] * w)[rest].sum() / np.sqrt(w[rest].sum()) if w[rest].sum() > 0 else 0.0
        mean = (v["amp"] * w).sum() / w.sum()
        var = 1 / np.maximum(w, 1e-12) + (0.1 * mean) ** 2  # 10%: dilution differs by product
        chi2 = float(np.sum((v["amp"] - mean) ** 2 / var))
        return {"snr_without_strongest": float(loo), "depth_chi2": chi2, "depth_dof": len(z) - 1,
                "depth_p": float(chi2dist.sf(chi2, len(z) - 1)) if len(z) > 1 else None}

    def optimise(self, depth):
        k0 = np.clip(np.sqrt(max(depth, 1e-5)), 5e-3, 0.3)
        scale = np.array([self.dur0 / 10, self.dur0 / 10 / self.span,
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

    @staticmethod
    def _long_enough(steps, tau, n_tau):
        """n_tau autocorrelation times for tc and P (published), half as many for the rest."""
        return steps > n_tau * tau[:2].max() and steps > 0.5 * n_tau * tau.max()

    def sample(self, p, rng, walkers=20, block=500, max_steps=12000, n_tau=50):
        """Two independent ensembles, extended together until both are long enough."""
        import emcee
        s = np.array([self.dur0 / 200, self.dur0 / 200 / self.span, 0.01 * p[2],
                      0.03, 0.01, 0.03, 0.03])
        lo, hi = self.lo + 1e-9 * (self.hi - self.lo), self.hi - 1e-9 * (self.hi - self.lo)
        runs = []
        for _ in range(2):
            x0 = np.clip(p + s * rng.normal(size=(walkers, 7)), lo + 1e-3 * s, hi - 1e-3 * s)
            for i in np.flatnonzero([not np.isfinite(self.logp(q)) for q in x0]):
                while not np.isfinite(self.logp(x0[i])):
                    x0[i] = np.clip(p + 0.3 * s * rng.normal(size=7), lo + 1e-3 * s, hi - 1e-3 * s)
            sm = emcee.EnsembleSampler(walkers, 7, self.logp, vectorize=True, moves=[
                (emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)])
            sm._random.seed(int(rng.integers(2**31)))
            runs.append([sm, x0])
        steps = 0
        while steps < max_steps:  # both ensembles grow together until both are long enough
            for r in runs:
                r[1] = r[0].run_mcmc(r[1], block)
            steps += block
            tau = np.max([r[0].get_autocorr_time(tol=0) for r in runs], axis=0)
            if np.all(np.isfinite(tau)) and self._long_enough(steps, tau, n_tau):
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
        info["converged"] = bool(self._long_enough(steps, tau, n_tau) and info["rhat_max"] < 1.02
                                 and 0.1 < info["acceptance"] < 0.8)
        return np.concatenate([q.reshape(-1, 7) for q in x]), info

    def timing_by_sector(self, p):
        """Offset of each sector from the linear ephemeris, with the shape held fixed."""
        half = np.exp(p[4]) * 0.75
        flat, sec = self.flat, self.sector

        def scan(grid, pick):
            q = np.repeat(p[None, :], len(grid), axis=0)
            return self.chi2_groups(q, p[0] + grid)[:, pick].sum(axis=1)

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
            out.append({"sector": int(s), "epoch": float(self.n[pick].mean()),
                        "oc": float(grid[j]),
                        "err": float(max((near.max() - near.min()) / 2, grid[1] - grid[0])),
                        "snr": float(np.sqrt(max(flat[pick].sum() - best, 0))), "edge": bool(edge)})
        return out


def _weighted_median(x, w):
    i = np.argsort(x)
    c = np.cumsum(w[i])
    return float(x[i][np.searchsorted(c, 0.5 * c[-1])])


def rephase_chi2(oc):
    """Chi-square of the per-sector offsets around their best straight line."""
    u = [o for o in oc if o["snr"] > MIN_SECTOR_SNR and not o["edge"]]
    if len(u) < 3:
        return None
    e, y, s = (np.array([o[k] for o in u]) for k in ("epoch", "oc", "err"))
    a = np.vstack([np.ones_like(e), e]).T / s[:, None]
    r = y / s - a @ np.linalg.lstsq(a, y / s, rcond=None)[0]
    c, dof = float(r @ r), len(u) - 2
    return {"chi2": c, "dof": dof, "p": float(chi2dist.sf(c, dof))}


def error_inflation(lin):
    """Factor for the timing errors when sectors scatter around the line more than expected."""
    return float(np.sqrt(lin["chi2"] / lin["dof"])) if lin and lin["p"] < 0.01 else 1.0


def run(data, seed, dur, depth, others=(), rng=None, screen=None, max_steps=12000):
    """Fit one planet. Returns (summary dict, posterior samples, fit object, best point).

    screen: optional function of the diagnostics known before sampling; when it returns False
    the object is going to be rejected anyway, and the chains are skipped (samples are None).
    """
    rng = rng or np.random.default_rng(1)
    fit = TransitFit(data, seed, dur, others, depth)
    p, skip = fit.optimise(depth), set()
    for _ in range(3):  # drop windows spoiled by artefacts, then fit again
        new = set(fit.bad_windows(p)) - skip
        if not new or len(skip | new) >= 0.5 * (fit.n_windows + len(skip)):
            break
        skip |= new
        fit = TransitFit(data, seed, dur, others, depth, skip)
        p = fit.optimise(depth)
    checks = {"fit_snr": float(np.sqrt(max(fit.flat.sum() - fit.chi2_groups(p)[0].sum(), 0))),
              "n_transits": fit.n_transits, "n_sectors": fit.n_sectors,
              "n_windows": fit.n_windows, "n_windows_rejected": len(skip), **fit.consistency(p)}
    if screen is not None and not screen(checks):
        return {**checks, "sampled": False, "converged": False}, None, fit, p
    x, info = fit.sample(p, rng, max_steps=max_steps)
    med, sd = np.median(x, axis=0), x.std(axis=0, ddof=1)
    c = fit.chi2_groups(p)[0]
    dof = fit.n_points - 2 * fit.n_windows - 7
    oc = fit.timing_by_sector(p)
    lin = rephase_chi2(oc)
    n30 = np.ceil((bjd_to_btjd(TARGET_BJD) - med[0]) / med[1])
    t30 = x[:, 0] + n30 * x[:, 1]
    inflate = error_inflation(lin)
    out = {
        "period": float(med[1]), "period_err": float(sd[1] * inflate),
        "t0_bjd": float(btjd_to_bjd(med[0])), "t0_err": float(sd[0] * inflate),
        "cov_t0_period": float(np.cov(x[:, 0], x[:, 1])[0, 1] * inflate**2),
        "rp_rs": float(med[2]), "rp_rs_err": float(sd[2]), "b": float(med[3]),
        "duration_h": float(np.exp(med[4]) * 24),
        "duration_err_h": float(np.exp(x[:, 4]).std() * 24),
        "t2030_bjd": float(btjd_to_bjd(np.median(t30))),
        "sigma_t2030": float(t30.std(ddof=1) * inflate), "error_inflation": inflate,
        "chi2_red": float(c.sum() / dof), "n_points": fit.n_points,
        **checks, "sampled": True, "linearity": lin, "sector_oc": oc, **info,
    }
    out["loss_ratio_new"] = out["sigma_t2030"] / (out["duration_h"] / 48)
    return out, x, fit, p
