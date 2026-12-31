"""Fill report/report.template.md with the numbers in results/, so that text and data agree."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

from . import notes, propagate

R = Path("results")
STATUS = {
    "recovered": "accepted ephemeris",
    "ambiguous_period": "consistent signal, but several periods fit equally well",
    "not_recovered": "no signal above the threshold at the catalogue phase and period",
    "not_converged": "chains did not converge; no ephemeris is given",
    "phase_conflict": "a stronger signal exists at another phase",
    "inconsistent_signal": "depths differ between transits, or one transit carries the signal",
    "weak_fit": "signal below the threshold once the full model is fitted",
    "no_data": "no usable light curve",
    "error": "processing error",
    "not_processed": "not fitted",
}


def table(rows):
    return "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows)


def words(d):
    return ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in d.items())


def lost_with_correlation(t, rho):
    """Clean objects lost if T0 and P had correlation rho in every row."""
    c = t[t.group == "clean"]
    a, b = c.sig_t0, c.n_orbits * c.sig_p
    s = np.sqrt(np.maximum(a**2 + b**2 + 2 * rho * a * b, 0))
    return int((s > c.half_duration_days).sum())


def wrong(g):
    """Accepted injections whose ephemeris misses the truth by more than 5 quoted errors."""
    return (g[["z_t0", "z_2030"]].abs() > 5).any(axis=1)


def calibration_text(d, name):
    g = d[d.outcome == "recovered"]
    out, flagged = wrong(g), ""
    if "flags" in g:
        bad = g["flags"].fillna("") != ""
        flagged = (f" ({int((out & ~bad).sum())} after the vetting flags, which set aside "
                   f"{int(bad.sum())} accepted objects in all)")
    rms = {c: float(np.sqrt(np.mean(g[c][~out] ** 2))) for c in ("z_t0", "z_period", "z_2030")}
    p68 = {c: float(np.percentile(g[c].abs(), 68.3)) for c in rms}
    failed = int((d.outcome == "error").sum())
    failed = f" ({failed} could not be run)" if failed else ""
    return (f"{name}: {len(d)} injections{failed}, {len(g)} accepted, "
            f"**{int(out.sum())} wrong by more than 5 quoted errors**{flagged}. For the rest, "
            f"the error divided by the quoted error has rms {rms['z_t0']:.2f} for T0, "
            f"{rms['z_period']:.2f} for P and "
            f"{rms['z_2030']:.2f} for the 2030 prediction (ideal: 1); the 68th percentiles, "
            f"outliers included, are {p68['z_t0']:.2f}, {p68['z_period']:.2f} and "
            f"{p68['z_2030']:.2f}.")


def against_literature(c):
    """2030 predictions of the refit and of the literature, in combined errors."""
    g = c[(c.status == "recovered") & (c.loss_ratio_new < 1) & (c.lit_loss_ratio < 1)]
    d = g.t2030_bjd - g.lit_t2030_bjd
    d = d - (d / g.new_period).round() * g.new_period
    z = (d / np.hypot(g.sigma_t2030, g.lit_sigma_t_days)).abs()
    return {"lit_n": len(z), "lit_out": int((z > 5).sum()),
            "lit_rms": f"{np.sqrt((z[z <= 5] ** 2).mean()):.2f}",
            "lit_p68": f"{np.percentile(z, 68.3):.2f}",
            "lit_far": int((d.abs() > g.half_duration_days).sum())}


def values():
    s = json.loads((R / "summary.json").read_text())
    man = json.loads(Path("data/manifest.json").read_text())
    c = pd.read_csv("catalog.csv", dtype={"toi": str})
    g = c[c.status == "recovered"]
    act = c.action.value_counts()
    t = propagate.propagate(propagate.load_toi("data/raw/toi.csv"))
    val = pd.read_csv(R / "validation/validation.csv")
    k = json.loads((R / "validation_kepler/summary.json").read_text())
    r1 = pd.read_csv(R / "calibration/round1_before_artefact_checks.csv")
    r1 = r1[r1.outcome == "recovered"]
    o = s["sensitivity"]["random"]["overlap_p5_p50_p95"]
    named = s["sensitivity"]["named"]
    disp = {"PC": "PC, candidate", "APC": "APC, ambiguous candidate", "CP": "CP, confirmed",
            "KP": "KP, known before TESS"}

    def back(r):
        return "not planned" if pd.isna(r.next_tess_month) else r.next_tess_month

    def num(x, f="{:.1f}"):
        return "-" if pd.isna(x) else f.format(x)

    obs = c[c.action == "observe"].head(20)
    rev = c[c.action == "review_first"].head(12)
    clean = t[t.group == "clean"]
    zp68 = float(np.percentile(g.period_shift_sigma.abs(), 68.3))
    lost = clean[clean.loss_ratio > 1]
    v = against_literature(c) | {
        "nonlin": int(c["flags"].fillna("").str.contains("nonlinear").sum()),
        "observe_rec": int(((c.action == "observe") & (c.status == "recovered")).sum()),
        "observe_sec": f"{g[g.action == 'observe'].n_sectors_available.median():.0f}",
        "miss": f"{(2 * norm.sf(1 / lost.loss_ratio)).sum():,.0f}",
        "lost_scaled": f"{(clean.loss_ratio * zp68 > 1).sum():,}", "zp68": f"{zp68:.2f}",
        "rescued": f"{c.newly_rescued.sum():,}",
        "fixed_safe": f"{(g.loss_ratio_safe <= 1).sum():,}",
        "untested": f"{g.linearity_p.isna().sum():,}",
        "lit_conflict": s["literature"]["published_values_in_conflict"],
        "lit_use": s["literature"]["of_which_uncontested_and_without_ttv"],
        "action_table": table((f"`{a}`", n) for a, n in act.items()),
        "flag_table": table((f"`{a}`", n) for a, n in c["flags"].dropna().str.split(
            ";").explode().value_counts().items()),
        "date": man["toi"]["downloaded_utc"][:10], "toi_rows": f"{man['toi']['rows']:,}",
        "toi_sha": man["toi"]["sha256"][:16] + "...", "included": f"{s['included']:,}",
        "clean": f"{s['groups']['clean']:,}", "unusable": s["groups"]["unusable"],
        "suspect": s["groups"]["suspect"], "lost_clean": f"{s['lost_clean']:,}",
        "lost_pct": f"{100 * s['lost_clean'] / s['groups']['clean']:.1f}",
        "lost_suspect": s["lost_suspect"], "phase_unc": s["phase_unconstrained_clean"],
        "ranked": f"{s['ranked']:,}", "unranked": s["unranked"],
        "lost_corr_plus": f"{lost_with_correlation(t, 1):,}",
        "lost_corr_minus": f"{lost_with_correlation(t, -1):,}",
        "unusable_reasons": words(s["unusable_reasons"]),
        "suspect_reasons": words(s["suspect_reasons"]),
        "disp_table": table((disp[d], x["total"], x["lost"],
                             f"{100 * x['lost'] / x['total']:.0f}%")
                            for d, x in s["by_disposition_clean"].items()),
        "lit_has": int(c.lit_loss_ratio.notna().sum()),
        "lit_ok": int((c.lit_loss_ratio <= 1).sum()),
        "ov5": f"{100 * o[0]:.0f}", "ov50": f"{100 * o[1]:.0f}", "ov95": f"{100 * o[2]:.0f}",
        "ov_equal": f"{100 * named['equal weights']['top_overlap']:.0f}",
        "ov_large": f"{100 * named['large planets preferred']['top_overlap']:.0f}",
        "processed": f"{(c.status != 'not_processed').sum():,}", "recovered": f"{len(g):,}",
        "fixed": f"{(g.loss_ratio_new <= 1).sum():,}",
        "resolved": int(act.get("use_new_ephemeris", 0) + act.get("use_published_ephemeris", 0)),
        "use_new": int(act.get("use_new_ephemeris", 0)),
        "use_published": int(act.get("use_published_ephemeris", 0)),
        "ground": int((c.action.eq("observe") & c.next_tess_sector.isna()).sum()),
        "back9": int((c.action.eq("observe") & (c.next_tess_sector <= 121)).sum()),
        "back10": int((c.action.eq("observe") & (c.next_tess_sector > 121)).sum()),
        "observe": int(act.get("observe", 0)), "review": int(act.get("review_first", 0)),
        "med_before": f"{g.loss_ratio.median():.1f}",
        "med_after": f"{g.loss_ratio_new.median():.2f}",
        "zp_med": f"{g.period_shift_sigma.abs().median():.2f}",
        "zp3": int((g.period_shift_sigma.abs() > 3).sum()), "zp3_exp": f"{0.0027 * len(g):.0f}",
        "status_table": table((x.replace("_", " "), n, STATUS.get(x, ""))
                              for x, n in c.status.value_counts().items()),
        "observe_table": "| Rank | TOI | Type | R (Earth) | Tmag | Ratio, TOI table | "
        "Ratio, refit | Refit outcome | TESS returns |\n"
        "|---|---|---|---|---|---|---|---|---|\n" + table(
            (r.rank, r.toi, r.tfopwg_disp, num(r.pl_rade), num(r.st_tmag), num(r.loss_ratio),
             num(r.loss_ratio_new), r.status.replace("_", " "), back(r)) for r in
            obs.itertuples()),
        "first_table": "| | TOI | Radius (Earth) | TESS magnitude | Error in 2030 / half duration "
        "| TESS returns |\n|---|---|---|---|---|---|\n" + table(
            (i, r.toi, num(r.pl_rade), num(r.st_tmag), num(r.loss_ratio, "{:.0f}"),
             back(r))
            for i, r in enumerate(obs.head(5).itertuples(), 1)),
        "review_table": "| Rank | TOI | Type | Sectors | Search S/N | Outcome | Flags |\n"
        "|---|---|---|---|---|---|---|\n" + table(
            (r.rank, r.toi, r.tfopwg_disp, num(r.n_sectors_available, "{:.0f}"), num(r.search_snr),
             r.status.replace("_", " "), "" if pd.isna(r.flags) else r.flags.replace(";", ", "))
            for r in rev.itertuples()),
        "validation_table": "| Planet | Outcome | Sectors | Fit minus reference (min) | Combined "
        "error (min) | Sigma | Sigma, ExoClock |\n|---|---|---|---|---|---|---|\n" + table(
            (r.planet, r.status.replace("_", " "), r.n_sectors, num(r.dt_min, "{:+.2f}"),
             num(np.hypot(r.fit_err_min, r.ref_err_min), "{:.2f}"), num(r.z_t, "{:+.1f}"),
             num(r.exoclock_z, "{:+.1f}")) for r in val.itertuples()),
        "kn": k["n"], "krec": k["status"].get("recovered", 0),
        "kmed_h": f"{k['holczer']['median_z']:+.2f}", "kmed_d": f"{k['dr25']['median_z']:+.2f}",
        "krms_h": f"{k['holczer']['rms_z']:.2f}", "krms_d": f"{k['dr25']['rms_z']:.2f}",
        "r1_wrong": int(wrong(r1).sum()), "r1_rec": len(r1),
    }
    warn = c[c.exofop_caution.notna()]
    v |= {"exo_date": man["exofop"]["downloaded_utc"][:10], "warn": len(warn),
          "warn_new": int((warn.action == "use_new_ephemeris").sum()),
          "caution_table": table((f"`{k}`", int(warn.exofop_caution.str.contains(k).sum()), int(
              (warn.exofop_caution.str.contains(k) & warn.action.eq("use_new_ephemeris")).sum()))
              for k in notes.CAUTIONS)}
    v["calib_text"] = calibration_text(pd.read_csv(R / "calibration/round2.csv"), "Second round")
    f = R / "injections.csv"
    if f.exists():
        v["calib_text"] += (
            "\n\nThe thresholds were tightened after seeing that round, so it cannot be the final "
            "test. " + calibration_text(pd.read_csv(f),
                                        "Third round, on other targets and with the rules frozen"))
    f = R / "null_search.json"
    v["null_text"] = ""
    if f.exists():
        n = json.loads(f.read_text())
        q = n["snr_p50_p90_p99_max"]
        v["null_text"] = (
            f"**False alarms.** The same search was run {n['trials']:,} times at wrong periods and "
            f"random epochs on {n['objects']} stars, with the known transits removed. The median "
            f"best signal-to-noise is {q[0]:.1f} and the 99th percentile {q[2]:.1f}; "
            f"{100 * n['false_alarm_rate_at_threshold']:.1f}% of the trials exceed the threshold "
            f"of 7. The number that also passes the consistency checks is {n['accepted']} "
            f"({100 * n['accepted'] / n['trials']:.2f}%).")
    j = pd.read_csv(R / "injections.csv")
    j = j[j.outcome == "recovered"]
    n = json.loads((R / "null_search.json").read_text())
    v |= {"inj_ok": len(j), "inj_bad": int((j[["z_t0", "z_2030"]].abs() > 5).any(axis=1).sum()),
          "null_n": f"{n['trials']:,}", "null_bad": n["accepted"]}
    h = json.loads(Path("blindtest/rehearsal.json").read_text())
    lo, hi = h["hits_new"]["interval95"]
    v |= {"reh_fit": h["objects_refitted"], "reh_acc": h["accepted"], "reh_n": h["objects"],
          "reh_new": h["hits_new"]["k"], "reh_toi": h["hits_toi"]["k"],
          "reh_ctl": h["hits_control"]["k"], "reh_pct": f"{100 * h['hits_new']['fraction']:.1f}",
          "reh_lo": f"{100 * lo:.1f}", "reh_hi": f"{100 * hi:.1f}"}
    g = json.loads((R / "gaia_dr4.json").read_text())
    x = c[c.gaia_companion == "transit_period"].sort_values("gaia_companion_msun")
    pct = (100 * g["irregular_with_other_companion"] / g["irregular"],
           100 * g["regular_with_other_companion"] / g["regular"])
    v |= {"gaia_ident": f"{g['identified']:,}", "gaia_same": len(x),
          "gaia_min": f"{g['smallest_mass_msun']:.2f}",
          "gaia_low": f"{g['smallest_mass_2sigma_msun']:.2f}",
          "gaia_chance": g["chance_matches_mean"], "gaia_max": g["chance_matches_max"],
          "gaia_front": g["companion_in_front"], "gaia_behind": g["companion_behind"],
          "gaia_rest": len(x) - g["companion_in_front"] - g["companion_behind"],
          "gaia_known": g["confirmed_or_known"],
          "gaia_new": int((x.action == "use_new_ephemeris").sum()),
          "gaia_obs": int((x.action == "observe").sum()),
          "gaia_unseen": int((~x.exofop_caution.fillna("").str.contains("possible_binary")).sum()),
          "gaia_other": int(c.gaia_companion.isin(["other_orbit", "acceleration"]).sum()),
          "gaia_irr": g["irregular"], "gaia_irr_yes": g["irregular_with_other_companion"],
          "gaia_reg": f"{g['regular']:,}", "gaia_reg_yes": g["regular_with_other_companion"],
          "gaia_irr_pct": round(pct[0]), "gaia_reg_pct": round(pct[1]),
          "gaia_table": table((r.toi, num(r.new_period, "{:.3f}") if pd.notna(r.new_period)
                               else num(r.pl_orbper, "{:.3f}"),
                               num(r.gaia_companion_msun, "{:.2f}"), f"`{r.action}`")
                              for r in x.itertuples())}
    f = Path("docs/refutation.md")
    v["refute_text"] = f.read_text(encoding="utf-8") if f.exists() else ""
    return v


def build():
    v = values()
    for source, target in (("report/report.template.md", "report/report.md"),
                           ("report/readme.template.md", "README.md")):
        text = Path(source).read_text(encoding="utf-8")
        for k, x in v.items():
            text = text.replace("{" + k + "}", str(x))
        Path(target).write_text(text, encoding="utf-8", newline="\n")
