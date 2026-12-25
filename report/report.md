# Lost transits: TESS candidates whose ephemerides will not survive to 2030

FelipeBeltranING. Data snapshot: 2026-12-25.

## Abstract

We propagate the published ephemerides of the 6,721 TESS Objects of Interest (TOIs) that are
candidates or planets (dispositions PC, APC, CP, KP) to 2030-01-01. Of the 6,575 with usable
data, **1,331 (20.2%) will have a 1-sigma mid-transit uncertainty larger than half
their transit duration**; 111 more cannot be evaluated and 35 have implausible inputs. We
rank 1,242 of the lost objects by urgency, planet radius, stellar brightness and transit
depth, and refit every TESS sector available for 219 of them. The refit recovers
149 ephemerides, and 128 of those are no longer lost. Together with ephemerides
already published elsewhere, **350 objects need a catalogue update and no telescope time**,
55 still need new observations, and 24 show no consistent transit in the TESS data and
should be examined by hand first. Neither the loss criterion nor the propagation is new (Sec. 7).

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

    sigma_T = sqrt(sigma_T0^2 + (N sigma_P)^2).

An object is lost when sigma_T > duration / 2. **The covariance between T0 and P is ignored**, because
the table does not publish it. The exact expression adds 2 N cov(T0, P). The term is positive when
T0 is quoted near the end of the data used and negative near the start, so individual
objects close to the threshold may change class. Limiting cases: with correlation +1 the count
of clean lost objects is 1,363, with -1 it is 1,296, against 1,331 with zero
correlation. The result is therefore insensitive to it.

"Lost" is a 1-sigma statement. At the threshold the transit still has a 68% chance of falling within half a
duration of the prediction. 81 objects are lost in the strong sense: sigma_T exceeds half a period, so
the phase is unknown.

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

290 of the 1,242 ranked objects have a published ephemeris with errors in the `ps` table (same star, period
within 1%). With the best of them, **255 are not lost**. This says nothing about the
accuracy of those errors, only about their size.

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

**Fit.** batman model with free mid-time, period, radius ratio, impact parameter, duration and two
limb-darkening parameters; circular orbit; a constant and a slope per transit marginalised
analytically; noise per sector scaled by its excess at the transit time scale. The reference epoch is
the centre of the data, which removes most of the T0-P correlation; the remaining covariance is
published and included in the 2030 error.

**Sampling.** Two independent emcee ensembles, extended until the chains exceed 50 autocorrelation times for
T0 and P and 25 for the rest, split R-hat below 1.02, and acceptance between 0.1 and 0.8.

**Rejections.** Windows with a poor fit or outlying depth are dropped. An object is not accepted if removing its
strongest transit leaves a signal-to-noise below 4 or if transit depths disagree (p < 0.001). If
sectors scatter around a straight line (p < 0.01) the errors are inflated.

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
than quoted. Some of this belongs to the references, which disagree with each other. **A cautious
user should multiply our errors by 1.4.**

![Validation](../figures/validation.png)

### 5.2 Are the errors honest?

Transits with known ephemerides were injected into the real light curves. The first round showed
errors with the right size but 5 wrong periods among 158 accepted objects, caused by instrumental dips; the
artefact checks above were added because of it. Second round: 200 injections, 162 accepted, **2 with a wrong period**. Pulls (error divided by quoted error) should have rms 1: T0 5.15, P 7.01, 2030 prediction 3.02; the 68th percentiles of their absolute values are 0.96, 1.06 and 1.03.

![Calibration](../figures/calibration.png)



![Detection](../figures/detection.png)

### 5.3 Results

| Outcome | Objects | Meaning |
|---|---|---|
| not processed | 1023 | not fitted |
| recovered | 149 | accepted ephemeris |
| ambiguous period | 29 | transits found, but several periods fit equally well |
| not recovered | 18 | no signal above the threshold at the catalogue phase and period |
| not converged | 14 | chains did not converge; no ephemeris is given |
| phase conflict | 4 | a stronger signal exists at another phase |
| inconsistent signal | 3 | depths differ between transits, or one transit carries the signal |
| weak fit | 2 | signal below the threshold once the full model is fitted |

128 of the 149 recovered objects fall below the loss threshold. The others have too short a
baseline: TESS saw them in one sector or a few adjacent ones. The median ratio sigma_T/(duration/2) goes
from 14.9 to 0.12. The new periods differ from the catalogue by 0.75 catalogue sigma in the median and by
more than 3 sigma in 11 of 149 cases; for a Gaussian one expects 0.

![Before and after](../figures/before_after.png)

## 6. What to observe first

Highest priorities whose ephemeris neither TESS nor the literature repairs:

| Rank | TOI | Type | R (Earth) | Tmag | Ratio, TOI table | Ratio, refit | Refit outcome |
|---|---|---|---|---|---|---|---|
| 4 | 2495.01 | PC | 1.9 | 12.2 | 36.2 | - | ambiguous period |
| 5 | 6678.01 | PC | 2.1 | 8.9 | 19.6 | - | not converged |
| 11 | 1835.01 | CP | 1.8 | 7.7 | 11.3 | - | ambiguous period |
| 17 | 5629.01 | PC | 3.9 | 10.5 | 55.0 | 25.5 | recovered |
| 27 | 5955.01 | PC | 1.7 | 10.3 | 17.4 | - | ambiguous period |
| 29 | 1802.01 | PC | 2.5 | 11.1 | 17.1 | 37.3 | recovered |
| 37 | 5783.01 | PC | 2.8 | 9.1 | 13.7 | - | ambiguous period |
| 39 | 5178.01 | KP | 3.2 | 10.8 | 19.4 | - | ambiguous period |
| 40 | 3665.01 | PC | 3.7 | 12.5 | 59.2 | - | ambiguous period |
| 41 | 5856.01 | PC | 4.4 | 11.0 | 29.7 | - | ambiguous period |
| 46 | 1413.01 | PC | 6.2 | 10.1 | 26.8 | - | not converged |
| 50 | 3694.01 | PC | 5.0 | 12.7 | 53.4 | - | ambiguous period |
| 56 | 6100.01 | PC | 3.2 | 11.9 | 21.6 | - | not converged |
| 59 | 2265.01 | PC | 2.5 | 9.1 | 13.7 | - | ambiguous period |
| 61 | 6249.02 | PC | 2.6 | 9.0 | 9.7 | - | ambiguous period |
| 66 | 1551.01 | PC | 6.4 | 10.0 | 25.8 | - | ambiguous period |
| 67 | 7340.02 | PC | 3.0 | 10.6 | 13.3 | 8.5 | recovered |
| 68 | 4331.01 | PC | 6.6 | 10.2 | 31.9 | - | not converged |
| 69 | 6873.01 | PC | 3.6 | 8.7 | 10.5 | - | ambiguous period |
| 79 | 4194.01 | APC | 6.5 | 12.5 | 45.5 | - | not converged |

Before spending telescope time, look at the objects where the TESS data show no consistent signal. A clear
example is TOI-1783.01: its catalogue depth predicts a signal-to-noise of 5 to 16 in each of 12
sectors where the phase is well known, and none shows more than 2.

| Rank | TOI | Type | Sectors | Search S/N | Outcome |
|---|---|---|---|---|---|
| 1 | 2023.01 | APC | 5 | 6.4 | not recovered |
| 9 | 1783.01 | PC | 40 | 3.5 | not recovered |
| 16 | 6044.01 | PC | 43 | 4.1 | not recovered |
| 20 | 5166.01 | PC | 4 | 6.8 | not recovered |
| 21 | 1538.01 | PC | 3 | 4.4 | not recovered |
| 25 | 1475.01 | PC | 3 | 5.4 | not recovered |
| 32 | 518.01 | PC | 3 | 6.6 | not recovered |
| 53 | 2474.01 | PC | 2 | 5.5 | not recovered |
| 64 | 261.02 | CP | 3 | 9.9 | phase conflict |
| 65 | 1631.01 | APC | 6 | 5.7 | not recovered |
| 71 | 1349.01 | APC | 22 | 4.0 | not recovered |
| 74 | 4393.01 | PC | 4 | 6.6 | not recovered |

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

**What this work adds:** the state of the whole TOI list in the 2026-12-25 snapshot; the separation between objects
that are lost and objects that are only out of date in one table; refitted ephemerides with covariances and
injection-tested errors for objects that are mostly unconfirmed candidates, outside the scope of the projects
above; and an open pipeline to repeat it. We searched the literature but not exhaustively, so an equivalent
recent study may exist. `docs/literature-notes.md` records how much of each paper was read.

## 8. Limitations

- Linear ephemerides only. Planets with transit-timing variations are flagged at best, not modelled.
- Catalogue radii and depths are taken as given. Grazing solutions leave the radius ratio poorly
  constrained; use the timing, not the radii, from this catalogue.
- Fast-rotating active stars (TOI-942, TOI-4399) defeat the simple detrending and end up under review.
- Recovering a periodic signal does not confirm a planet: eclipsing binaries can pass.
- Rejections favour purity. Some rejected objects are probably real, for example TOI-3299.01.
- The weights and thresholds are choices, stated above and easy to change.



## References

- Dragomir, D., et al. 2019, arXiv:1906.02197
- Edwards, B., et al. 2020, arXiv:2005.01684
- Foreman-Mackey, D., et al. 2013, arXiv:1202.3665 (emcee)
- Guerrero, N. M., et al. 2021, arXiv:2103.12538 (TOI catalogue)
- Ivshina, E. S., & Winn, J. N. 2022, arXiv:2202.03401
- Kokori, A., et al. 2021, arXiv:2110.13863; 2022, arXiv:2209.09673; 2025, arXiv:2511.14407
- Kreidberg, L. 2015, arXiv:1507.08285 (batman)
- Shan, S.-S., et al. 2023, ApJS, 264, 37, arXiv:2111.06678
- Zellem, R. T., et al. 2020, PASP, 132, 054401, arXiv:2003.09046

Holczer et al. (2016) and Chachan et al. (2019) are cited only as sources of ephemerides in the archive's
table; the papers were not opened.
