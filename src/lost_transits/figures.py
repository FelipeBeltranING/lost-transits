"""Figures for the README and the report. Each one reads only files in results/ and catalog.csv."""

import json
from pathlib import Path

import matplotlib
import matplotlib.ticker
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID, QUIET = "#191919", "#666666", "#e6e6e6", "#c4c4c4"
OUT = Path("figures")


def style():
    plt.rcParams.update({
        "font.size": 10, "axes.edgecolor": QUIET, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
        "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7,
        "axes.axisbelow": True, "legend.frameon": False, "figure.dpi": 100, "savefig.dpi": 180,
        "savefig.bbox": "tight", "axes.titlesize": 11, "axes.titlelocation": "left",
        "axes.titlepad": 10})


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)


def threshold(t):
    c = t[t.group == "clean"]
    fig, ax = plt.subplots(figsize=(6.4, 5))
    x, y = c.pl_trandurh / 2, c.sigma_t_days * 24
    for m, col, lab in ((~c.lost, QUIET, "kept"), (c.lost, ORANGE, "lost")):
        ax.scatter(x[m], y[m], s=7, color=col, alpha=0.6, lw=0, label=f"{lab} ({m.sum():,})")
    lim = np.array([0.08, 30])
    ax.plot(lim, lim, color=INK, lw=1.2)
    ax.annotate("σ$_T$ = duration / 2", (9, 9), (9.5, 4.2), color=INK, fontsize=9)
    ax.set(xscale="log", yscale="log", xlim=lim, xlabel="Half of the transit duration [h]",
           ylabel="Mid-transit uncertainty on 2030-01-01 [h]",
           title="TOI ephemerides propagated to 2030")
    ax.legend(loc="lower right", markerscale=2.5)
    save(fig, "threshold")


def sensitivity(s):
    d = pd.Series({k: v["top_overlap"] for k, v in s["sensitivity"]["named"].items()})
    d = d.sort_values() * 100
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    ax.barh(d.index, d, color=BLUE, height=0.62)
    for i, v in enumerate(d):
        ax.text(v + 1.5, i, f"{v:.0f}", va="center", fontsize=9)
    ax.set(xlim=(0, 105), xlabel="Objects of the baseline top 100 that stay in it",
           title="Ranking under other weights")
    ax.grid(axis="y", visible=False)
    save(fig, "ranking_sensitivity")


def validation(v):
    v = v.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    y = np.arange(len(v))
    ax.axvline(0, color=INK, lw=1)
    e = np.hypot(v.fit_err_min, v.ref_err_min)
    ax.errorbar(v.dt_min, y + 0.13, xerr=e, fmt="o", color=BLUE, ms=6, lw=1.6,
                label="against the pre-TESS reference")
    e = np.hypot(v.fit_err_min, v.exoclock_err_min)
    ax.errorbar(v.exoclock_dt_min, y - 0.17, xerr=e, fmt="s", color=ORANGE, ms=5.5, lw=1.6,
                label="against ExoClock (includes TESS data)")
    ax.set_yticks(y, v.planet)
    ax.set(xlabel="Fitted minus reference mid-transit time [min], 1σ combined",
           title="Validation on ten confirmed planets")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.13), ncol=2, fontsize=9)
    save(fig, "validation")


def calibration(d):
    g = d[d.outcome == "recovered"]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    q = np.linspace(0, 5, 300)
    from scipy.stats import norm
    ax.plot(q, 2 * norm.cdf(q) - 1, color=INK, lw=1.4, ls="--", label="ideal (Gaussian)")
    for c, col, lab in (("z_t0", BLUE, "mid-time"), ("z_2030", ORANGE, "2030 prediction")):
        z = np.sort(np.abs(g[c].dropna()))
        ax.step(z, np.arange(1, len(z) + 1) / len(z), color=col, lw=2, where="post", label=lab)
    ax.set(xlim=(0, 5), ylim=(0, 1.02), xlabel="|fitted − injected| / quoted error",
           ylabel="Fraction of injections", title="Injected transits: are the errors honest?")
    ax.legend(loc="lower right")
    save(fig, "calibration")


def before_after(c):
    r = c[c.status == "recovered"]
    if r.empty:
        return
    fig, ax = plt.subplots(figsize=(6.4, 5))
    ax.scatter(r.loss_ratio, r.loss_ratio_new, s=16, color=BLUE, alpha=0.6, lw=0)
    ax.axhline(1, color=INK, lw=1.2)
    ax.text(r.loss_ratio.max(), 1.12, "loss threshold", ha="right", fontsize=9)
    ax.set(xscale="log", yscale="log", xlabel="σ$_T$ / (duration/2) in 2030, TOI table",
           ylabel="Same ratio after refitting all sectors",
           title=f"{len(r)} recovered ephemerides")
    ticks = [t for t in (1, 2, 5, 10, 20, 50, 100) if r.loss_ratio.min() < t < r.loss_ratio.max()]
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    save(fig, "before_after")


def detection(c, null):
    fig, ax = plt.subplots(figsize=(6.4, 4))
    b = np.linspace(2, 40, 60)
    for x, col, lab in ((null.snr, QUIET, "no planet (wrong ephemeris)"),
                        (c.search_snr.dropna(), BLUE, "ranked TOIs")):
        x = np.clip(x, b[0], b[-1])
        ax.hist(x, b, weights=np.full(len(x), 100 / len(x)), color=col, alpha=0.75, label=lab)
    ax.axvline(7, color=INK, lw=1.2)
    ax.text(7.3, ax.get_ylim()[1] * 0.95, "threshold", fontsize=9, va="top")
    ax.set(xlabel="Best box signal-to-noise (last bin: 40 or more)", ylabel="Percent of searches",
           title="Real signals against the search noise")
    ax.legend(loc="center", bbox_to_anchor=(0.6, 0.55))
    save(fig, "detection")


def make_all():
    style()
    s = json.loads(Path("results/summary.json").read_text())
    threshold(pd.read_csv("results/propagated.csv"))
    sensitivity(s)
    validation(pd.read_csv("results/validation/validation.csv"))
    c = pd.read_csv("catalog.csv")
    before_after(c)
    for path, f in (("results/injections.csv", calibration),
                    ("results/null_search.csv", lambda d: detection(c, d))):
        if Path(path).exists():
            f(pd.read_csv(path))
