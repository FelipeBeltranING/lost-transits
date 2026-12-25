## 9. Independent review

A separate agent received the first 100 results with instructions to refute them, using its own search code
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

Its last point, that catalogue period errors look underestimated, is discussed in Section 5.3. Ranks above 100 were not
part of this review. The convergence rule was also relaxed after the first 100 fits: T0 and P must meet the
full criteria, while shape parameters only need R-hat below 1.1. This affects grazing transits, and
`shape_converged` marks them in the catalogue.
