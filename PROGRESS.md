# Progress log

Resume here. Environment: Python 3.12, `pip install -e .[dev]`. Raw data and light curves are
not in git; `lost-transits fetch` downloads the tables (the archive changes weekly, so counts
will drift; `data/manifest.json` holds the date and hash of the snapshot used).

## Status
- [x] Phase 0-3: package, tables (snapshot 2026-12-25), propagation, ranking, sensitivity
- [x] Phase 4: validation on 10 precise planets, and on 14 further Kepler planets
- [x] Phase 5: refit of ranks 1-100, split among four agents
- [x] Phase 6: independent refutation of ranks 1-100 (docs/refutation.md) and corrections
- [x] Phase 7: ranks 101-1242; second refutation and corrections
- [x] Phase 8: longer chains for unconverged fits; third injection round; null test
- [x] Phase 9: final catalogue, figures, README, report
- [x] Phase 10: presentation (README, light and dark figures, citation file), release v1.0.0
- [x] Phase 11: web viewer, published with GitHub Pages
- [x] Phase 12: ExoFOP comments and cautions, release v1.1.0
- [x] Phase 13: archive on Zenodo with a DOI, release v1.1.1
- [x] Phase 14: rules and predictions of the blind test published before the data, release v1.2.0
- [x] Phase 15: when TESS returns to each object, in catalogue, report and viewer, release v1.3.0
- [x] Phase 16: observation planner in the viewer, checked against astropy, release v1.4.0
- [x] Phase 17: weekly update of the catalogue with new sectors, proposed for review, release v1.5.0
- [x] Phase 18: companion stars from Gaia DR4, release v1.6.0
- [ ] Phase 19: run the blind test (`blindtest/PROTOCOL.md`); verdict when sector 121 is public or on 2028-03-01

## Decisions
1. Validation runs before the top 100, so a faulty fit is fixed first.
2. N counts orbits to the first transit at or after 2030-01-01T00:00 (ceil).
3. The larger of the two one-sided errors is used. In this snapshot they are all symmetric.
4. `unusable` rows (missing or zero inputs) and `suspect` rows (implausible inputs) are counted
   apart and never filled. Suspect objects are not ranked.
5. The TOI documentation does not state the time standard of pl_tranmid nor the confidence level
   of the errors. We assume TDB and 1 sigma and say so.
6. "Lost" describes the TOI table. Lost objects are cross-matched with the archive `ps` table,
   because many confirmed planets already have a better published ephemeris.
7. Radius score favours small planets. This is the most influential choice: reversing it leaves
   almost none of the top 100 unchanged.
8. Free disk was 12 GB at the start: FITS files are deleted after extracting compact arrays.
9. lightkurve's search hung for minutes, so MAST is queried directly and lightkurve only reads
   the files.
10. The first validation showed no coding error but deviations of 2.5-8 sigma for three Kepler
   planets. References were not swapped after seeing the result. A further test on 14 Kepler
   planets, chosen by rule, showed no bias and an rms of 1.3-1.4 sigma. We continued with that
   caveat instead of claiming full agreement, and use 1.4 as a safety factor.
11. Injection round 1: 8 of 158 accepted ephemerides wrong by more than 5 errors, mostly from data
   artefacts. Added:
   depth clipping, window rejection, leave-one-out signal, depth consistency.
12. Round 2 left 2 of 162; thresholds went from 16 to 25 (chi-square margin) and from
   1e-4 to 1e-3 (depth probability). Because they were tuned on round 2, round 3 uses other targets.
13. Results are stored per object and reassessed with the current rules when the catalogue is built.
14. After the first 100: timing convergence is enough to accept an ephemeris (R-hat of T0 and P
   below 1.01, others below 1.1), because grazing shapes mix very slowly.
15. The referee proved errors in TOI-6685.01 and TOI-498.01. Vetting added for all objects:
   absent transits, odd-even depths, non-linear sector times. Published values must agree with
   each other. ExoFOP rows no longer count as literature.
16. The second referee proved two periods twice too long. Added: depth at half phase, published
   multiples of the period, stricter absent-sector test, and the other fixes in docs/refutation.md.
17. Round 3 of the injections ran with the rules frozen after both reviews: 1 of 155 accepted
   ephemerides wrong by more than 5 errors (5.2).
18. The first null test left the real transits in the data and gave 6% false alarms. With them
   removed: 0.7% above the threshold and 1 of 1145 after the checks.

19. The web viewer draws at most 8 sectors per object, always with the first and the last. Its data
   are binned light curves computed from the same detrended flux as the fits, committed in
   viewer/data so that the page needs neither a server nor the raw data.

20. The comments of the TESS team on ExoFOP were added on 2026-12-26 (UTC), after the actions were decided.
   They are shown as a caution and change no action, so the published counts stay the same.

21. Blind test: thresholds were fixed before the rehearsal gave a result and kept afterwards. Its misses were not used to change any rule.

22. The rehearsal exposed a crash in `TransitFit` when no cadence lies near the predicted transits. The same crash had silently
   skipped the final checks of six accepted objects in v1.0.0 to v1.1.1: TOI-5390.01, 5633.01, 5643.01, 5678.01, 7054.01 and 7470.01. The
   checks were repeated: all six pass, and no action or ephemeris changes. Five empty cells of `odd_even_z` are now filled.

23. `next_tess_sector` uses the pointings of tess-point 0.9.5, which equal the tables of MIT (Year 9) and of NASA's Cycle 10 call.
   It informs the choice of targets and changes no action. The frozen files of the blind test were not touched.
24. Rebuilding the catalogue used to move the last digit of a few values. Stored results are now kept as they are when the rules do not
   change them.

25. The planner gives the chance of a whole transit in the observable hours, not a list of predicted times: for the 88 objects without a planned
   TESS sector the median error is about 5 hours. Its noise model rests on assumptions, stated in docs/planner.md.

26. Updates are proposed in a branch with an issue, never published alone: a changed ephemeris deserves a look. Rehearsed on 12 stars (14
   objects) with sectors 97 to 109 hidden: all 14 ended with the published status and action; eleven with identical numbers, two within
   0.1 of their error, and one rejected in both.

27. Gaia DR4 shows that 46 objects are stars or brown dwarfs. They stay in the catalogue with a warning and their action does not change, for the
   same reason as in decision 20. The blind test keeps its frozen list, which includes the ones that have a new ephemeris.

## Incidents
- The laptop ran out of battery and hibernated from 03:19 to 10:38 on 2026-12-25. Jobs survived.
- Two worker pools died: one through a time limit of ours, one probably for lack of memory. The
  runner now restarts them.
- Some QLP sectors have no good cadences or a non-positive median flux; they are listed per object.
- MAST offers a SPOC product labelled sector 1751 (January 2026). It holds normal data and is used.
