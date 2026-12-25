# Progress log

Resume here. Environment: Python 3.12, `pip install -e .[dev]`. Raw data and light curves are
not in git; `lost-transits fetch` downloads the tables (the archive changes weekly, so counts
will drift; `data/manifest.json` holds the date and hash of the snapshot used).

## Status
- [x] Phase 0-3: package, tables (snapshot 2026-12-25), propagation, ranking, sensitivity
- [ ] Phase 4: validation on 10 precise planets
- [ ] Phase 5: refit of ranks 1-100
- [ ] Phase 6: independent refutation
- [ ] Phase 7: figures, README, report, CI
- [ ] Phase 8: further batches of 100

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
