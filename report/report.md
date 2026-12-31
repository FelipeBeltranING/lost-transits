# Lost transits: TESS candidates whose ephemerides will not survive to 2030

FelipeBeltranING. Data snapshot: 2026-12-25.

## Abstract

We propagate the published ephemerides of the 6,721 TESS Objects of Interest (TOIs) that are
candidates or planets (dispositions PC, APC, CP, KP) to 2030-01-01. Of the 6,575 with usable
data, **1,331 (20.2%) will have a 1-sigma mid-transit uncertainty larger than half
their transit duration**; 111 more cannot be evaluated and 35 have implausible inputs. We
rank 1,242 of the lost objects by urgency, planet radius, stellar brightness and transit
depth, and refit all of them with every TESS sector available. The refit recovers
1,074 ephemerides. After widening the errors by 1.4 and removing doubtful cases, 827 of them are
safe for 2030, and 655 of those had no usable published ephemeris. Adding 49 objects
already solved in the literature, **876 objects need a catalogue update and no telescope time**.
152 still need new observations, and 214 have no clean linear signal in the TESS data, or known timing variations,
and should be examined by hand first. Neither the loss criterion nor the propagation is new (Sec. 7).

**Contents:** [1. Data](#1-data) · [2. Loss criterion](#2-loss-criterion) ·
[3. Lost or out of date?](#3-is-it-lost-or-only-out-of-date-in-one-table) · [4. Priority](#4-priority) · [5. Refit](#5-refit) ·
[6. What to observe first](#6-what-to-observe-first) · [7. Related work](#7-related-work-and-what-is-not-new) ·
[8. Limitations](#8-limitations) · [9. Independent review](#9-independent-review) · [References](#references)

![A lost transit](../figures/example.png)

*A lost transit. The TOI table places it in the shaded band; the points are the transits observed in that sector,
aligned with the prediction (grey: data; blue: 15-minute means).*

## 1. Data

- **TOI table**, NASA Exoplanet Archive TAP service, 8,183 rows, downloaded 2026-12-25
  (SHA-256 `2c820c473f97d418...`). Column names and units were checked against the archive's column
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
of clean lost objects is 1,363, with -1 it is 1,296, against 1,331 with zero
correlation. The result is therefore insensitive to it.

"Lost" is a 1-sigma statement. At the threshold the transit still has a 68% chance of falling within half a
duration of the prediction. 81 objects are lost in the strong sense: sigma_T exceeds half a period, so
the phase is unknown. If all errors are Gaussian, about 1,065 of the 1,331 will really miss by more than half a
duration.

| Disposition | Clean | Lost | Fraction |
|---|---|---|---|
| APC, ambiguous candidate | 488 | 142 | 29% |
| CP, confirmed | 808 | 135 | 17% |
| KP, known before TESS | 599 | 137 | 23% |
| PC, candidate | 4680 | 917 | 20% |

**Counted apart, never filled in.** Unusable (111): period missing 94, period err missing 12, duration missing 4, t0 err missing 3, period err zero 1. Suspect (35, of which 5
would be lost): duration err exceeds value 20, duration err missing 14, t0 err exceeds duration 4, duration too long for period 1, t0 outside tess mission 1. One object may have several reasons. They are listed in
`results/excluded.csv`.

![Uncertainty in 2030 against half the duration](../figures/threshold.png)

## 3. Is it lost, or only out of date in one table?

285 of the 1,242 ranked objects have a published ephemeris with errors in the `ps` table (same star, period
within 1%, or a simple multiple of it with matching epochs; rows credited to ExoFOP repeat the TOI list and are left out). With the smallest published error, 257
are not lost. A small error is not proof of a good ephemeris: in 29 of these the published values disagree
with each other in 2030, or with the TOI epoch, by more than half a transit, and some planets have known timing variations. **218
objects are uncontested.**

## 4. Priority

| Component | Weight | Scale (0 to 1) | Reason |
|---|---|---|---|
| Urgency | 0.40 | log of sigma_T/(duration/2), 1 to 30 | The question asked; grows without bound if nothing is done |
| Radius | 0.25 | log, 16 to 2 Earth radii | Small planets are the scarce part of the list |
| Brightness | 0.20 | Tmag 14 to 7 | Sets which facilities can help |
| Depth | 0.15 | log, 200 to 10,000 ppm | Detectability of one transit; lowest because it is tied to radius |

The weights are a judgement. Under random weights scattered around them (5,000 draws, standard
deviation about 0.1 each), the median draw keeps 79% of the top 100 (5th to 95th percentile: 43% to 92%). Equal
weights keep 85%. **The choice that matters is the direction of the radius term**: if large planets
are preferred, 2% of the top 100 remains. `top100_frequency` in the catalogue gives how often each
object stays in the top 100. 89 lost objects have no usable radius and are listed unranked.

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

| Planet | Outcome | Sectors | Fit minus reference (min) | Combined error (min) | Sigma | Sigma, ExoClock |
|---|---|---|---|---|---|---|
| Kepler-93 b | recovered | 7 | -2.86 | 3.30 | -0.9 | - |
| Kepler-68 b | recovered | 11 | -4.53 | 1.82 | -2.5 | - |
| K2-100 b | recovered | 5 | +0.81 | 1.17 | +0.7 | - |
| Kepler-94 b | recovered | 12 | -4.17 | 1.38 | -3.0 | - |
| GJ 1132 b | recovered | 6 | +1.50 | 4.04 | +0.4 | -0.5 |
| K2-18 b | ambiguous period | 2 | -7.93 | 3.04 | -2.6 | -2.8 |
| HAT-P-11 b | recovered | 11 | -0.97 | 0.12 | -8.4 | +0.2 |
| WASP-182 b | recovered | 5 | +5.47 | 2.79 | +2.0 | +0.1 |
| XO-5 b | recovered | 2 | +0.81 | 0.74 | +1.1 | +0.8 |
| TrES-2 b | recovered | 11 | +0.11 | 0.08 | +1.5 | +1.6 |

Nine of ten are recovered. K2-18 b is correctly flagged as ambiguous: TESS saw two consecutive transits. The
agreement is not perfect. HAT-P-11 b differs from Holczer et al. (2016) by about a minute, many
times the quoted errors, but agrees with ExoClock and with a separate pre-TESS ephemeris (Chachan et al.
2019, as tabulated by the archive). Kepler-94 b and Kepler-68 b differ by 2.5 to 3 sigma from every
Kepler-era value, which we cannot explain by the reference alone.

To tell chance from a bias, we repeated the test on 14 further Kepler planets chosen by a fixed rule. All 14 are
recovered; median offsets are +0.13 sigma (Holczer et al.) and -0.12 sigma (Kepler DR25), and rms
1.44 and 1.26. There is no bias, but ten-year extrapolations scatter about 1.3 to 1.4 times more
than quoted. Some of this belongs to the references, which disagree with each other. **The catalogue therefore gives the fitted errors, but calls an ephemeris
safe only if it stays below the threshold with errors 1.4 times larger** (`loss_ratio_safe`).

![Validation](../figures/validation.png)

### 5.2 Are the errors honest?

Transits with known ephemerides were injected into the real light curves. The first round showed
errors with the right size but 8 ephemerides wrong by more than 5 quoted errors among 158 accepted objects,
mostly caused by instrumental dips; the artefact checks above were added because of it. Second round: 200 injections, 162 accepted, **2 wrong by more than 5 quoted errors**. For the rest, the error divided by the quoted error has rms 1.02 for T0, 1.07 for P and 1.01 for the 2030 prediction (ideal: 1); the 68th percentiles, outliers included, are 0.96, 1.06 and 1.03.

The thresholds were tightened after seeing that round, so it cannot be the final test. Third round, on other targets and with the rules frozen: 200 injections (4 could not be run), 155 accepted, **1 wrong by more than 5 quoted errors** (1 after the vetting flags, which set aside 9 accepted objects in all). For the rest, the error divided by the quoted error has rms 1.07 for T0, 1.08 for P and 1.07 for the 2030 prediction (ideal: 1); the 68th percentiles, outliers included, are 0.99, 1.02 and 1.00.

![Calibration](../figures/calibration.png)

**The vetting flags are cautious.** In the third round they set aside 9 of 155 accepted injections, all with a correct
ephemeris; 6 were `nonlinear_times`. In the catalogue 38 of 1,074 objects carry that flag, about the same rate, so most of
them are probably noise and not real timing variations. The flag means "check", not "varies".

**False alarms.** The same search was run 1,145 times at wrong periods and random epochs on 229 stars, with the known transits removed. The median best signal-to-noise is 3.1 and the 99th percentile 6.4; 0.7% of the trials exceed the threshold of 7. The number that also passes the consistency checks is 1 (0.09%).

![Detection](../figures/detection.png)

### 5.3 Prediction of held-out sectors

The 383 objects with data on both sides of September 2025 were refitted with the earlier sectors alone (up to 96), and the 267 that
passed the rules of the catalogue were compared with sectors 97 to 109. In each star the strongest dip of the new sector was searched at every
phase, without using the prediction. It lay within half a duration of our prediction in 235 of 240 stars (97.9%, 95% interval
95.2% to 99.3%), of the TOI table in 97, and of a random phase in 0. The rules were developed with these sectors in view, so this is a rehearsal and not a blind
test. The blind test uses sectors 110 to 121; its rules and predictions are in [`blindtest/PROTOCOL.md`](../blindtest/PROTOCOL.md).

### 5.4 Results

| Outcome | Objects | Meaning |
|---|---|---|
| recovered | 1074 | accepted ephemeris |
| not recovered | 55 | no signal above the threshold at the catalogue phase and period |
| inconsistent signal | 42 | depths differ between transits, or one transit carries the signal |
| ambiguous period | 38 | consistent signal, but several periods fit equally well |
| phase conflict | 14 | a stronger signal exists at another phase |
| weak fit | 12 | signal below the threshold once the full model is fitted |
| not converged | 7 | chains did not converge; no ephemeris is given |

905 of the 1,074 recovered objects fall below the loss threshold with the fitted errors and 895 with
errors 1.4 times larger. Most of the others have too short a baseline: the 118 accepted objects left in the
"observe" group have a median of 1 sector of data. 366 accepted objects have fewer than three usable sectors, so a deviation from a linear ephemeris could not be
tested (`linearity_p` is empty). The median ratio sigma_T/(duration/2) goes
from 5.6 to 0.09. The new periods differ from the catalogue by 0.75 catalogue sigma in the median and by
more than 3 sigma in 47 of 1,074 cases; for a Gaussian one expects 3. The 68th percentile is
1.17 sigma. **Catalogue period errors are therefore somewhat too small, and the headline count is probably an underestimate**:
if all TOI errors were 1.17 times larger, 1,401 objects would be lost instead of 1,331.

**Comparison with the literature.** 198 refitted objects also have a published ephemeris good enough for 2030. The two
2030 predictions differ by 1.35 combined errors rms, leaving out 8 objects beyond 5; the 68th percentile is 1.22. In
8 objects the difference exceeds half a transit; the catalogue flags those above 3 combined errors. This supports the factor of 1.4, although many
published values include some of the same TESS data.

| Action in `catalog.csv` | Objects |
|---|---|
| `use_new_ephemeris` | 827 |
| `review_first` | 214 |
| `observe` | 152 |
| `use_published_ephemeris` | 49 |

| Flag | Objects |
|---|---|
| `nonlinear_times` | 38 |
| `ttv` | 16 |
| `published_conflict` | 16 |
| `missing_transits` | 15 |
| `signal_at_half_phase` | 11 |
| `odd_even_depths` | 10 |
| `duration_mismatch` | 5 |
| `published_period_differs` | 3 |
| `large_period_shift` | 3 |
| `noise_as_strong` | 1 |

**Comments of the TESS team.** `exofop_comment` copies the public comment of each object in ExoFOP's TOI table, downloaded on
2026-12-26. In 67 objects the comment puts the planet or its times in doubt, 31 of them among those with a new
ephemeris, and `exofop_caution` says how. The cautions were found by searching for fixed expressions and then read one by one. We
added them after the actions were decided and they change none: a corrected time is valid for an eclipsing binary too. Read them before
asking for telescope time. TOI-2601.01, the example at the top of the README, is one of them (possible binary).

| Caution | Objects | With a new ephemeris |
|---|---|---|
| `possible_binary` | 40 | 21 |
| `false_positive` | 2 | 0 |
| `possible_ttv` | 1 | 1 |
| `period_unsure` | 26 | 9 |

![Before and after](../figures/before_after.png)

### 5.5 Companion stars in Gaia DR4

Gaia DR4 was published in December 2026, after the refits. We looked for the 1,228 stars that we could identify in its tables of
non-single stars ([method](../docs/gaia.md)).

**46 objects are almost certainly not planets.** The velocity of their star repeats with the period of the transits, and the mass
needed to move it that much is at least 0.06 solar masses in all of them (0.05 at 2 sigma), well above that of a planet.
Three checks support the match:

- Drawing the transit periods at random among our objects gives 0.32 matches on average and never more than 3.
- In 30 of them the transit falls when the orbit puts the companion in front of the star, and in 12 when it is behind,
  that is, when the star hides a companion that shines. The remaining 4 are off by more than 4 of our estimated errors.
  At random phases about 17 of the 46 would agree with one of the two, because some orbits are poorly measured.
- None of the 270 confirmed or known planets of the catalogue is among them.

For TOI-121.01 the ExoFOP comment gives a star of 0.121 solar masses; the Gaia orbit gives 0.12.

Of the 46, 34 have a new ephemeris, which is still right for the eclipse, and 4 are in the list of objects to
observe. 36 have no caution about a binary star in our reading of ExoFOP. The orbits are Gaia's; Badul (2026) fitted the dated
velocities of Gaia DR4 to other TOIs and reports 26 more, two of them in our catalogue (TOI-3232.01 and TOI-4196.01).

| TOI | Period (d) | Transiting object (solar masses) | Action |
|---|---|---|---|
| 6887.01 | 6.585 | 0.06 | `use_new_ephemeris` |
| 6218.01 | 5.157 | 0.06 | `use_new_ephemeris` |
| 6117.01 | 9.863 | 0.07 | `use_new_ephemeris` |
| 5627.01 | 7.558 | 0.10 | `observe` |
| 4193.01 | 6.509 | 0.10 | `use_new_ephemeris` |
| 6106.01 | 6.424 | 0.11 | `use_new_ephemeris` |
| 2203.01 | 3.056 | 0.11 | `use_new_ephemeris` |
| 947.01 | 7.316 | 0.12 | `observe` |
| 7934.01 | 2.707 | 0.12 | `use_new_ephemeris` |
| 121.01 | 14.774 | 0.12 | `review_first` |
| 5913.01 | 10.151 | 0.13 | `use_new_ephemeris` |
| 352.01 | 11.623 | 0.15 | `review_first` |
| 6568.01 | 17.437 | 0.15 | `use_new_ephemeris` |
| 6790.01 | 6.104 | 0.15 | `use_new_ephemeris` |
| 2602.01 | 7.235 | 0.16 | `use_new_ephemeris` |
| 4176.01 | 3.210 | 0.18 | `use_new_ephemeris` |
| 668.01 | 4.379 | 0.18 | `use_new_ephemeris` |
| 3396.01 | 6.471 | 0.20 | `use_new_ephemeris` |
| 5860.01 | 5.249 | 0.24 | `use_new_ephemeris` |
| 6567.01 | 4.949 | 0.25 | `use_new_ephemeris` |
| 1784.01 | 2.094 | 0.26 | `review_first` |
| 3291.01 | 9.067 | 0.27 | `use_new_ephemeris` |
| 5677.01 | 3.848 | 0.30 | `use_new_ephemeris` |
| 5444.01 | 10.278 | 0.31 | `use_new_ephemeris` |
| 948.01 | 12.711 | 0.33 | `use_new_ephemeris` |
| 4978.01 | 4.721 | 0.33 | `use_new_ephemeris` |
| 7167.01 | 13.725 | 0.34 | `observe` |
| 3487.01 | 16.011 | 0.35 | `use_new_ephemeris` |
| 5269.01 | 2.734 | 0.36 | `use_new_ephemeris` |
| 6235.01 | 7.821 | 0.39 | `review_first` |
| 6548.01 | 8.547 | 0.44 | `review_first` |
| 1115.01 | 4.453 | 0.57 | `review_first` |
| 3756.01 | 4.423 | 0.58 | `use_new_ephemeris` |
| 4259.01 | 8.962 | 0.59 | `review_first` |
| 4657.01 | 8.113 | 0.60 | `use_new_ephemeris` |
| 1119.01 | 10.959 | 0.62 | `use_new_ephemeris` |
| 5307.01 | 5.298 | 0.64 | `use_new_ephemeris` |
| 5906.01 | 30.117 | 0.64 | `use_new_ephemeris` |
| 6566.01 | 7.582 | 0.68 | `use_new_ephemeris` |
| 2272.01 | 32.801 | 0.70 | `review_first` |
| 2819.01 | 4.391 | 0.74 | `use_new_ephemeris` |
| 5475.01 | 10.054 | 0.84 | `use_new_ephemeris` |
| 2462.01 | 12.872 | 0.84 | `use_new_ephemeris` |
| 1850.01 | 7.393 | 0.84 | `observe` |
| 4404.01 | 39.624 | 1.00 | `use_new_ephemeris` |
| 5948.01 | 7.905 | 1.09 | `use_new_ephemeris` |

**Irregular transit times often come with a companion.** Another 154 objects belong to stars with a companion at a different period
or with a bent path. Among the 38 with irregular transit times there are 16 (42%), against 102 of
1,036 (10%) of the other refitted ones. A companion moves the star towards us and away, and the light of the transit takes
less or more time to arrive. We have not checked object by object that this is the cause.

## 6. What to observe first

Highest priorities whose ephemeris neither TESS nor the literature repairs:

| Rank | TOI | Type | R (Earth) | Tmag | Ratio, TOI table | Ratio, refit | Refit outcome | TESS returns |
|---|---|---|---|---|---|---|---|---|
| 4 | 2495.01 | PC | 1.9 | 12.2 | 36.2 | - | ambiguous period | 2026-12 |
| 17 | 5629.01 | PC | 3.9 | 10.5 | 55.0 | 26.1 | recovered | not planned |
| 27 | 5955.01 | PC | 1.7 | 10.3 | 17.4 | - | ambiguous period | not planned |
| 29 | 1802.01 | PC | 2.5 | 11.1 | 17.1 | 44.9 | recovered | not planned |
| 37 | 5783.01 | PC | 2.8 | 9.1 | 13.7 | - | ambiguous period | 2028-07 |
| 40 | 3665.01 | PC | 3.7 | 12.5 | 59.2 | - | ambiguous period | not planned |
| 41 | 5856.01 | PC | 4.4 | 11.0 | 29.7 | - | ambiguous period | 2028-07 |
| 50 | 3694.01 | PC | 5.0 | 12.7 | 53.4 | - | ambiguous period | 2027-10 |
| 52 | 2268.01 | PC | 3.1 | 10.1 | 17.9 | 0.8 | recovered | 2027-10 |
| 61 | 6249.02 | PC | 2.6 | 9.0 | 9.7 | - | ambiguous period | not planned |
| 66 | 1551.01 | PC | 6.4 | 10.0 | 25.8 | - | ambiguous period | not planned |
| 67 | 7340.02 | PC | 3.0 | 10.6 | 13.3 | 8.2 | recovered | not planned |
| 69 | 6873.01 | PC | 3.6 | 8.7 | 10.5 | - | ambiguous period | not planned |
| 83 | 7483.01 | PC | 1.3 | 12.3 | 9.7 | 21.4 | recovered | 2027-04 |
| 88 | 7481.01 | PC | 2.6 | 11.1 | 9.4 | 11.3 | recovered | 2027-03 |
| 100 | 3880.01 | PC | 8.1 | 13.1 | 30.9 | 23.6 | recovered | not planned |
| 105 | 5448.01 | PC | 6.8 | 12.2 | 20.0 | 7.8 | recovered | not planned |
| 112 | 5398.02 | CP | 3.3 | 9.6 | 9.1 | 6.5 | recovered | not planned |
| 116 | 5548.01 | PC | 2.7 | 9.9 | 8.9 | - | ambiguous period | not planned |
| 121 | 2256.01 | PC | 2.3 | 10.4 | 7.8 | - | ambiguous period | 2027-10 |

"TESS returns" is the middle of the first planned sector after the data used here (`next_tess_month` in the catalogue). It comes from the
pointings of Years 9 and 10 distributed with `tess-point`, sectors 110 to 134, which are provisional. Of the 152 objects to observe, 50 should be
seen again by September 2027 and 14 more by September 2028. The other 88 are not in any planned sector: only
another telescope can recover them in that time. A new sector does not guarantee a solution, because transits can fall in gaps or be too weak.

Before spending telescope time, look at the objects where the TESS data show no clean linear signal. A clear
example is TOI-1783.01: its catalogue depth predicts a signal-to-noise of 5 to 16 in each of 12
sectors where the phase is well known, and none shows more than 2.

| Rank | TOI | Type | Sectors | Search S/N | Outcome | Flags |
|---|---|---|---|---|---|---|
| 1 | 2023.01 | APC | 5 | 6.4 | not recovered |  |
| 9 | 1783.01 | PC | 40 | 3.5 | not recovered |  |
| 11 | 1835.01 | CP | 2 | 10.4 | inconsistent signal |  |
| 12 | 4552.01 | CP | 4 | 16.8 | recovered | nonlinear_times |
| 16 | 6044.01 | PC | 43 | 4.1 | not recovered |  |
| 20 | 5166.01 | PC | 4 | 6.8 | not recovered |  |
| 21 | 1538.01 | PC | 3 | 4.4 | not recovered |  |
| 25 | 1475.01 | PC | 3 | 5.4 | not recovered |  |
| 32 | 518.01 | PC | 3 | 6.6 | not recovered |  |
| 35 | 6838.01 | KP | 1 | 8.5 | recovered | ttv |
| 39 | 5178.01 | KP | 2 | 7.1 | weak fit |  |
| 47 | 4071.01 | PC | 6 | 12.5 | recovered | missing_transits |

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

**What this work adds:** the state of the whole TOI list in the 2026-12-25 snapshot; the separation between objects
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

## 9. Independent review

**Ranks 1 to 100.** A separate agent received the first 100 results with instructions to refute them, using its own search code
and none of ours. It reproduced every count and all 64 periods accepted at that point. When the last group of sectors
was held out, the ephemeris predicted it within about 2 sigma in 32 of 33 objects. It also proved these
errors, which were then corrected for the whole catalogue:

| Finding | Correction |
|---|---|
| TOI-6685.01: a sector lacks its transit at the predicted time; the artefact filter had discarded it | Accepted ephemerides are now compared with every covered transit, discarding none. Absent transits and sector times that scatter off a line (p < 0.001) send the object to review |
| TOI-498.01: odd and even transits differ in depth, as in an eclipsing binary at twice the period | Odd-even test added; differences above 4 sigma and 20% go to review |
| The smallest published error was trusted without checks; one such ephemeris misses the transits by 34 h | Published values must agree with each other and with the TOI epoch. ExoFOP rows, which repeat the TOI list, are not used |
| Planets with known timing variations received a linear ephemeris | Those planets are flagged and sent to review |
| Errors are optimistic against external references | A factor 1.4 is applied before calling an ephemeris safe |
| Unconverged fits were listed as needing telescope time | They go to review, after a rerun with longer chains |
| Repairs already available in the literature were counted as ours | Reported separately |

Its last point, that catalogue period errors look underestimated, is discussed in Section 5.4.

**Ranks 101 to 1242.** A second agent, also with its own code, checked a random sample of 60 accepted ephemerides and found no
failure (rate below 6% at 95% confidence). It ran cheaper checks on all 847 then marked `use_new_ephemeris`: holding
out the last group of sectors, 502 of 510 testable predictions fell within half a duration. It judged six of the 847 wrong or
doubtful. Corrections, applied to every object:

| Finding | Correction |
|---|---|
| TOI-2345.02 and TOI-6812.01 have periods twice the spacing of the observed transits | The depth half an orbit away is measured; a dip above 5 sigma and 20% of the transit goes to review. This also catches deep secondary eclipses |
| Published ephemerides at 1/3, 1/2, 2 or 3 times the TOI period were missed | They are matched and flagged `published_period_differs` |
| TOI-540.01 has a sector without transits | Threshold for absent sectors lowered from 5 to 3 sigma |
| TOI-278.01: noise nearly as strong as the signal. TOI-2272.01: fitted duration 2.7 times the catalogue one | Two flags added, `noise_as_strong` and `duration_mismatch` |
| Weak or inconsistent signals were labelled "ambiguous" and sent to telescopes | Those tests now come first |
| Old papers made good published ephemerides look contested | TESS transits settle the conflict when they can |
| Doubtful refits were still recommended with the published ephemeris | They go to review |
| The ratio after the refit used the fitted duration, not the catalogue one | Same duration in both; the decision uses the shorter |

No third review followed, so these last corrections were checked only by us, on the cases named above. The convergence rule was also relaxed after the first 100 fits: T0 and P must meet the
full criteria, while shape parameters only need R-hat below 1.1. This affects grazing transits, and
`shape_converged` marks them in the catalogue.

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
