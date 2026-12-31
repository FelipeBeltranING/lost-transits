# Lost transits: TESS candidates whose ephemerides will not survive to 2030

FelipeBeltranING. Data snapshot: {date}.

## Abstract

We propagate the published ephemerides of the {included} TESS Objects of Interest (TOIs) that are
candidates or planets (dispositions PC, APC, CP, KP) to 2030-01-01. Of the {clean} with usable
data, **{lost_clean} ({lost_pct}%) will have a 1-sigma mid-transit uncertainty larger than half
their transit duration**; {unusable} more cannot be evaluated and {suspect} have implausible inputs. We
rank {ranked} of the lost objects by urgency, planet radius, stellar brightness and transit
depth, and refit all of them with every TESS sector available. The refit recovers
{recovered} ephemerides. After widening the errors by 1.4 and removing doubtful cases, {use_new} of them are
safe for 2030, and {rescued} of those had no usable published ephemeris. Adding {use_published} objects
already solved in the literature, **{resolved} objects need a catalogue update and no telescope time**.
{observe} still need new observations, and {review} have no clean linear signal in the TESS data, or known timing variations,
and should be examined by hand first. Neither the loss criterion nor the propagation is new (Sec. 7).

**Contents:** [1. Data](#1-data) · [2. Loss criterion](#2-loss-criterion) ·
[3. Lost or out of date?](#3-is-it-lost-or-only-out-of-date-in-one-table) · [4. Priority](#4-priority) · [5. Refit](#5-refit) ·
[6. What to observe first](#6-what-to-observe-first) · [7. Related work](#7-related-work-and-what-is-not-new) ·
[8. Limitations](#8-limitations) · [9. Independent review](#9-independent-review) · [References](#references)

![A lost transit](../figures/example.png)

*A lost transit. The TOI table places it in the shaded band; the points are the transits observed in that sector,
aligned with the prediction (grey: data; blue: 15-minute means).*

## 1. Data

- **TOI table**, NASA Exoplanet Archive TAP service, {toi_rows} rows, downloaded {date}
  (SHA-256 `{toi_sha}`). Column names and units were checked against the archive's column
  documentation and `TAP_SCHEMA`: `pl_orbper` in days, `pl_tranmid` in BJD, `pl_trandurh` in hours,
  `pl_trandep` in ppm, `pl_rade` in Earth radii, `st_tmag` in TESS magnitudes.
- The documentation states neither the time standard of `pl_tranmid` nor the confidence level of
  the errors. We take TDB and 1 sigma. The validation supports TDB at the level of the TESS
  light curves; the confidence level remains an assumption.
- **Published planets**: the archive's `ps` table, and the ExoClock database, both dated and hashed
  in `data/manifest.json`.
- **Light curves**: one product per sector, SPOC 2-min, else TESS-SPOC, else QLP, from MAST. The FITS
  headers were checked to be BJD_TDB - 2457000 in every file.

## 2. Loss criterion

N is the number of orbits from `pl_tranmid` to the first transit at or after 2030-01-01T00:00, and

```math
\sigma_T = \sqrt{\sigma_{T_0}^2 + (N \sigma_P)^2}
```

An object is lost when sigma_T > duration / 2. **The covariance between T0 and P is ignored**, because
the table does not publish it. The exact expression adds 2 N cov(T0, P). The term is positive when
T0 is quoted near the end of the data used and negative near the start, so individual
objects close to the threshold may change class. Limiting cases: with correlation +1 the count
of clean lost objects is {lost_corr_plus}, with -1 it is {lost_corr_minus}, against {lost_clean} with zero
correlation. The result is therefore insensitive to it.

"Lost" is a 1-sigma statement. At the threshold the transit still has a 68% chance of falling within half a
duration of the prediction. {phase_unc} objects are lost in the strong sense: sigma_T exceeds half a period, so
the phase is unknown. If all errors are Gaussian, about {miss} of the {lost_clean} will really miss by more than half a
duration.

| Disposition | Clean | Lost | Fraction |
|---|---|---|---|
{disp_table}

**Counted apart, never filled in.** Unusable ({unusable}): {unusable_reasons}. Suspect ({suspect}, of which {lost_suspect}
would be lost): {suspect_reasons}. One object may have several reasons. They are listed in
`results/excluded.csv`.

![Uncertainty in 2030 against half the duration](../figures/threshold.png)

## 3. Is it lost, or only out of date in one table?

{lit_has} of the {ranked} ranked objects have a published ephemeris with errors in the `ps` table (same star, period
within 1%, or a simple multiple of it with matching epochs; rows credited to ExoFOP repeat the TOI list and are left out). With the smallest published error, {lit_ok}
are not lost. A small error is not proof of a good ephemeris: in {lit_conflict} of these the published values disagree
with each other in 2030, or with the TOI epoch, by more than half a transit, and some planets have known timing variations. **{lit_use}
objects are uncontested.**

## 4. Priority

| Component | Weight | Scale (0 to 1) | Reason |
|---|---|---|---|
| Urgency | 0.40 | log of sigma_T/(duration/2), 1 to 30 | The question asked; grows without bound if nothing is done |
| Radius | 0.25 | log, 16 to 2 Earth radii | Small planets are the scarce part of the list |
| Brightness | 0.20 | Tmag 14 to 7 | Sets which facilities can help |
| Depth | 0.15 | log, 200 to 10,000 ppm | Detectability of one transit; lowest because it is tied to radius |

The weights are a judgement. Under random weights scattered around them (5,000 draws, standard
deviation about 0.1 each), the median draw keeps {ov50}% of the top 100 (5th to 95th percentile: {ov5}% to {ov95}%). Equal
weights keep {ov_equal}%. **The choice that matters is the direction of the radius term**: if large planets
are preferred, {ov_large}% of the top 100 remains. `top100_frequency` in the catalogue gives how often each
object stays in the top 100. {unranked} lost objects have no usable radius and are listed unranked.

![Ranking under other weights](../figures/ranking_sensitivity.png)

## 5. Refit

**Recovery.** All sectors are folded on a grid of periods within 8 sigma_P of the catalogue, and a box is
scanned over phase. A signal counts if its epoch agrees with the catalogue T0, its signal-to-noise is
at least 7, and it beats every separate period by at least 25 in chi-square.

**Fit.** `batman` model with free mid-time, period, radius ratio, impact parameter, duration and two
limb-darkening parameters; circular orbit; a constant and a slope per transit marginalised
analytically; noise per sector scaled by its excess at the transit time scale. The reference epoch is
the centre of the data, which removes most of the T0-P correlation; the remaining covariance is
published and included in the 2030 error.

**Sampling.** Two independent emcee ensembles, extended until the chains exceed 50 autocorrelation times for
T0 and P and 25 for the rest, split R-hat below 1.02, and acceptance between 0.1 and 0.8. When only
shape parameters fall short, the timing is accepted if its own R-hat is below 1.01 and the others are below 1.1.

**Rejections.** Windows with a poor fit or outlying depth are dropped. An object is not accepted if removing its
strongest transit leaves a signal-to-noise below 4 or if transit depths disagree (p < 0.001). If
sectors scatter around a straight line (p < 0.01) the errors are inflated. Accepted solutions are then compared
with every covered transit, including the dropped ones. These go to review: absent transits, odd and even transits of
different depth, a dip half an orbit away, strong timing scatter (p < 0.001), a fitted duration more than 2.5 times
off, a period more than 8 catalogue errors off, or an inverted light curve with a signal almost as strong.

### 5.1 Validation

Ten confirmed planets were fixed before fitting, with ephemerides that predate and exclude TESS. Each started
from its TOI row degraded to 20 times the loss threshold.

{validation_table}

Nine of ten are recovered. K2-18 b is correctly flagged as ambiguous: TESS saw two consecutive transits. The
agreement is not perfect. HAT-P-11 b differs from Holczer et al. (2016) by about a minute, many
times the quoted errors, but agrees with ExoClock and with a separate pre-TESS ephemeris (Chachan et al.
2019, as tabulated by the archive). Kepler-94 b and Kepler-68 b differ by 2.5 to 3 sigma from every
Kepler-era value, which we cannot explain by the reference alone.

To tell chance from a bias, we repeated the test on {kn} further Kepler planets chosen by a fixed rule. All {krec} are
recovered; median offsets are {kmed_h} sigma (Holczer et al.) and {kmed_d} sigma (Kepler DR25), and rms
{krms_h} and {krms_d}. There is no bias, but ten-year extrapolations scatter about 1.3 to 1.4 times more
than quoted. Some of this belongs to the references, which disagree with each other. **The catalogue therefore gives the fitted errors, but calls an ephemeris
safe only if it stays below the threshold with errors 1.4 times larger** (`loss_ratio_safe`).

![Validation](../figures/validation.png)

### 5.2 Are the errors honest?

Transits with known ephemerides were injected into the real light curves. The first round showed
errors with the right size but {r1_wrong} ephemerides wrong by more than 5 quoted errors among {r1_rec} accepted objects,
mostly caused by instrumental dips; the artefact checks above were added because of it. {calib_text}

![Calibration](../figures/calibration.png)

**The vetting flags are cautious.** In the third round they set aside 9 of 155 accepted injections, all with a correct
ephemeris; 6 were `nonlinear_times`. In the catalogue {nonlin} of {recovered} objects carry that flag, about the same rate, so most of
them are probably noise and not real timing variations. The flag means "check", not "varies".

{null_text}

![Detection](../figures/detection.png)

### 5.3 Prediction of held-out sectors

The {reh_fit} objects with data on both sides of September 2025 were refitted with the earlier sectors alone (up to 96), and the {reh_acc} that
passed the rules of the catalogue were compared with sectors 97 to 109. In each star the strongest dip of the new sector was searched at every
phase, without using the prediction. It lay within half a duration of our prediction in {reh_new} of {reh_n} stars ({reh_pct}%, 95% interval
{reh_lo}% to {reh_hi}%), of the TOI table in {reh_toi}, and of a random phase in {reh_ctl}. The rules were developed with these sectors in view, so this is a rehearsal and not a blind
test. The blind test uses sectors 110 to 121; its rules and predictions are in [`blindtest/PROTOCOL.md`](../blindtest/PROTOCOL.md).

### 5.4 Results

| Outcome | Objects | Meaning |
|---|---|---|
{status_table}

{fixed} of the {recovered} recovered objects fall below the loss threshold with the fitted errors and {fixed_safe} with
errors 1.4 times larger. Most of the others have too short a baseline: the {observe_rec} accepted objects left in the
"observe" group have a median of {observe_sec} sector of data. {untested} accepted objects have fewer than three usable sectors, so a deviation from a linear ephemeris could not be
tested (`linearity_p` is empty). The median ratio sigma_T/(duration/2) goes
from {med_before} to {med_after}. The new periods differ from the catalogue by {zp_med} catalogue sigma in the median and by
more than 3 sigma in {zp3} of {recovered} cases; for a Gaussian one expects {zp3_exp}. The 68th percentile is
{zp68} sigma. **Catalogue period errors are therefore somewhat too small, and the headline count is probably an underestimate**:
if all TOI errors were {zp68} times larger, {lost_scaled} objects would be lost instead of {lost_clean}.

**Comparison with the literature.** {lit_n} refitted objects also have a published ephemeris good enough for 2030. The two
2030 predictions differ by {lit_rms} combined errors rms, leaving out {lit_out} objects beyond 5; the 68th percentile is {lit_p68}. In
{lit_far} objects the difference exceeds half a transit; the catalogue flags those above 3 combined errors. This supports the factor of 1.4, although many
published values include some of the same TESS data.

| Action in `catalog.csv` | Objects |
|---|---|
{action_table}

| Flag | Objects |
|---|---|
{flag_table}

**Comments of the TESS team.** `exofop_comment` copies the public comment of each object in ExoFOP's TOI table, downloaded on
{exo_date}. In {warn} objects the comment puts the planet or its times in doubt, {warn_new} of them among those with a new
ephemeris, and `exofop_caution` says how. The cautions were found by searching for fixed expressions and then read one by one. We
added them after the actions were decided and they change none: a corrected time is valid for an eclipsing binary too. Read them before
asking for telescope time. TOI-2601.01, the example at the top of the README, is one of them (possible binary).

| Caution | Objects | With a new ephemeris |
|---|---|---|
{caution_table}

![Before and after](../figures/before_after.png)

### 5.5 Companion stars in Gaia DR4

Gaia DR4 was published in December 2026, after the refits. We looked for the {gaia_ident} stars that we could identify in its tables of
non-single stars ([method](../docs/gaia.md)).

**{gaia_same} objects are almost certainly not planets.** The velocity of their star repeats with the period of the transits, and the mass
needed to move it that much is at least {gaia_min} solar masses in all of them ({gaia_low} at 2 sigma), well above that of a planet.
Three checks support the match:

- Drawing the transit periods at random among our objects gives {gaia_chance} matches on average and never more than {gaia_max}.
- In {gaia_front} of them the transit falls when the orbit puts the companion in front of the star, and in {gaia_behind} when it is behind,
  that is, when the star hides a companion that shines. The remaining {gaia_rest} are off by more than 4 of our estimated errors.
  At random phases about 17 of the {gaia_same} would agree with one of the two, because some orbits are poorly measured.
- None of the {gaia_known} confirmed or known planets of the catalogue is among them.

For TOI-121.01 the ExoFOP comment gives a star of 0.121 solar masses; the Gaia orbit gives 0.12.

Of the {gaia_same}, {gaia_new} have a new ephemeris, which is still right for the eclipse, and {gaia_obs} are in the list of objects to
observe. {gaia_unseen} have no caution about a binary star in our reading of ExoFOP. The orbits are Gaia's; Badul (2026) fitted the dated
velocities of Gaia DR4 to other TOIs and reports 26 more, two of them in our catalogue (TOI-3232.01 and TOI-4196.01).

| TOI | Period (d) | Transiting object (solar masses) | Action |
|---|---|---|---|
{gaia_table}

**Irregular transit times often come with a companion.** Another {gaia_other} objects belong to stars with a companion at a different period
or with a bent path. Among the {gaia_irr} with irregular transit times there are {gaia_irr_yes} ({gaia_irr_pct}%), against {gaia_reg_yes} of
{gaia_reg} ({gaia_reg_pct}%) of the other refitted ones. A companion moves the star towards us and away, and the light of the transit takes
less or more time to arrive. We have not checked object by object that this is the cause.

## 6. What to observe first

Highest priorities whose ephemeris neither TESS nor the literature repairs:

{observe_table}

"TESS returns" is the middle of the first planned sector after the data used here (`next_tess_month` in the catalogue). It comes from the
pointings of Years 9 and 10 distributed with `tess-point`, sectors 110 to 134, which are provisional. Of the {observe} objects to observe, {back9} should be
seen again by September 2027 and {back10} more by September 2028. The other {ground} are not in any planned sector: only
another telescope can recover them in that time. A new sector does not guarantee a solution, because transits can fall in gaps or be too weak.

Before spending telescope time, look at the objects where the TESS data show no clean linear signal. A clear
example is TOI-1783.01: its catalogue depth predicts a signal-to-noise of 5 to 16 in each of 12
sectors where the phase is well known, and none shows more than 2.

{review_table}

## 7. Related work, and what is not new

**Not new:**

- **The criterion.** Zellem et al. (2020) call an ephemeris stale when its 1-sigma error reaches half the
  transit duration, give the propagation with the covariance term, propose figures of merit to rank
  targets, and apply it to the TOIs of the time: 45% at risk one year after the last observation and 83% after five.
- **Propagating TESS ephemerides.** Dragomir et al. (2019) used 30 minutes as the limit and a linear sum of the
  two errors, and expected 81% of simulated TESS planets to expire within a year. They also sorted
  follow-up by depth and duration.
- **The quadrature formula without covariance** appears in Edwards et al. (2020), among others.
- **Maintaining ephemerides.** The ExoClock project (Kokori et al. 2021, 2022, 2025) keeps homogeneous ephemerides
  for 620 planets with a stricter goal, one twelfth of the duration, and includes TESS data.
- **Refitting TESS light curves for timing.** Ivshina & Winn (2022) did it for hundreds of hot Jupiters, and
  Shan et al. (2023) showed that some TOI ephemerides are offset by more than their errors.

- **Losing and finding a planet.** Thygesen et al. (2024) recovered K2-2 b, about 40 sigma away from its discovery ephemeris.
- **Period aliases after long gaps**, the cause of many of our ambiguous periods, were studied by Cooke et al. (2020), who
  simulated planets with one transit in each of two TESS campaigns.
- **Uniform reprocessing of TOIs.** Tschudi (2026) searched and vetted 461 M-dwarf TOI hosts with all their data, with stricter
  false-positive tests than ours. Nabbie et al. (2026) catalogued timing variations in 175 multi-TOI systems; planets in such
  systems may not follow our linear ephemerides.

**What this work adds:** the state of the whole TOI list in the {date} snapshot; the separation between objects
that are lost and objects that are only out of date in one table; refitted ephemerides with covariances and
injection-tested errors for objects that are mostly unconfirmed candidates, outside the scope of the projects
above; and an open pipeline to repeat it. We searched the literature but not exhaustively, so an equivalent
recent study may exist. `docs/literature-notes.md` records how much of each paper was read.

## 8. Limitations

- Linear ephemerides only. Planets with known or detected transit-timing variations are flagged, not modelled.
- Catalogue radii and depths are taken as given. Grazing solutions leave the radius ratio poorly
  constrained; use the timing, not the radii, from this catalogue.
- Fast-rotating active stars (TOI-942, TOI-4399) defeat the simple detrending; for these two we rely on published ephemerides,
  which our refit could not check.
- Recovering a periodic signal does not confirm a planet. The odd-even and half-orbit tests catch some eclipsing
  binaries, not all; centroids were not examined. The comments of the TESS team on ExoFOP (Section 5) and
  Gaia DR4 (Section 5.5) name some that ours missed.
- Rejections favour purity. Some rejected objects are probably real, for example TOI-3299.01.
- The weights and thresholds are choices, stated above and easy to change.

{refute_text}
## References

- Badul, A. 2026, Zenodo, record 24969301 (description read)
- Cooke, B. F., et al. 2020, arXiv:2011.05832 (abstract read)
- Dragomir, D., et al. 2019, arXiv:1906.02197
- Edwards, B., et al. 2020, arXiv:2005.01684
- Foreman-Mackey, D., et al. 2013, arXiv:1202.3665 (emcee)
- Gaia Collaboration, Gaia DR4, 2026 (archive tables). Credit: ESA/Gaia/DPAC
- Guerrero, N. M., et al. 2021, arXiv:2103.12538 (TOI catalogue)
- Ivshina, E. S., & Winn, J. N. 2022, arXiv:2202.03401
- Kokori, A., et al. 2021, arXiv:2110.13863; 2022, arXiv:2209.09673; 2025, arXiv:2511.14407
- Kreidberg, L. 2015, arXiv:1507.08285 (batman)
- Nabbie, E., et al. 2026, arXiv:2606.17218 (abstract read)
- Shan, S.-S., et al. 2023, ApJS, 264, 37, arXiv:2111.06678
- Thygesen, E., et al. 2024, arXiv:2409.07019 (abstract read)
- Tschudi, Y. 2026, arXiv:2607.23781 (abstract and passages on ephemerides read)
- Zellem, R. T., et al. 2020, PASP, 132, 054401, arXiv:2003.09046

Holczer et al. (2016) and Chachan et al. (2019) are cited only as sources of ephemerides in the archive's
table; the papers were not opened.
