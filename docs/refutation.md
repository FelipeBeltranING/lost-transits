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

Its last point, that catalogue period errors look underestimated, is discussed in Section 5.3.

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
