# Blind test of the ephemerides with new TESS sectors

Published with version 1.2.0, before any light curve of sector 110 or later was public. The release date and its Zenodo
DOI fix the rules, the predictions and the code. Later changes go under "Deviations", never into the text above it.

## Question

Do the transits of new TESS sectors fall where the ephemerides of version 1.1.1 put them?

## Objects

- Every object with action `use_new_ephemeris` in version 1.1.1: 827. None is removed by hand, not even those with an
  ExoFOP caution. The 152 objects to observe and the 214 to review are not part of the test.
- `predictions.csv` holds their frozen ephemerides and transit shapes, next to the values of the TOI table.
- Sectors 110 to 121 (October 2026 to September 2027). The provisional pointings put 267 objects in them; `schedule.csv` lists
  the times. We expect roughly 200 stars able to decide. The sectors that really hold data are used, not the schedule.
- One light curve per sector: SPOC 2-minute, else TESS-SPOC, else QLP, as in the catalogue.

## Measurement

`src/lost_transits/blindtest.py` treats one sector at a time:

1. It looks for the strongest box-shaped dip at every phase of the orbit, with the frozen period and duration. The
   prediction plays no part in choosing the dip, so a wrong ephemeris cannot confirm itself.
2. A sector decides only if the frozen transit model should reach a signal-to-noise ratio of 8 there. That number comes from
   the noise and the coverage, not from the presence of a dip.
3. **Hit**: a dip with a ratio of at least 5 lies within half a transit duration of the prediction, and no dip at another phase
   is better by more than 25 in chi-square. The duration is the shorter of the catalogue and the fitted one.
4. **Miss**: everything else, including transits that do not appear and stronger dips caused by artefacts or other planets.
5. One vote per star: its first sector able to decide. If two objects of a star qualify in that sector, the lower TOI number votes.
6. The same rule is applied to the prediction of the TOI table, and to a random phase of the same light curves (control).

## Verdict

| Result | Condition |
|---|---|
| Passed | At least 95% hits, and the lower end of the 95% Clopper-Pearson interval is at least 90% |
| Failed | The upper end of that interval is below 95% |
| Inconclusive | Anything else, or fewer than 50 stars |
| Invalid | More than 5% of the controls are hits |

Two further questions, reported whatever the verdict:

- **Are the errors honest?** z is the timing difference of each hit divided by the combined error of prediction and measurement.
  Yes if 1.4826 times the median of |z| is at most 1.4, our safety factor, and at most 2% of the hits have |z| above 4.2.
- **Is the new ephemeris better than the TOI table?** Counted in the stars where the two predictions differ by more than one
  transit duration.

## Calendar

- The verdict is computed once, when the light curves of sector 121 are public or on 1 March 2028, whichever comes first.
- Results before that may be shown, labelled "interim". They change nothing in this file.
- The verdict will be published in this repository whatever it is, with every miss listed.

## What was known when this was published

- MAST listed no light curves of sectors 110 or 111 (checked on 2026-12-30). It already held full-frame **images** of both. We have not
  opened or used them.
- The catalogue uses sectors up to 109.
- The thresholds of the measurement and of the verdict were set before the rehearsal below gave any result, and were not changed after
  it. The conditions on the errors and the limit of 2% were added after seeing it.

## Rehearsal

The whole procedure was run on old data. The 383 ranked objects with sectors both before and after September 2025 were
refitted using sectors up to 96 only; 267 passed the rules of the catalogue. They were then tested with sectors 97 to 109 (15 September 2025 to
31 October 2026).

| Prediction | Hits among 240 stars | 95% interval |
|---|---|---|
| Our method | 235 (97.9%) | 95.2% to 99.3% |
| TOI table | 97 (40.4%) | 34.2% to 46.9% |
| Random phase | 0 | 0% to 1.5% |

- In the 115 stars where the two predictions differ by more than one duration, ours was right in 113 and the table in none.
- Errors: 1.4826 times the median of |z| is 1.26; 2 of 234 hits exceed 4.2, and the rms is 1.95 because of such outliers.
- Misses: TOI-4692.01, TOI-2470.02, TOI-1097.02, TOI-7912.01 and TOI-6685.01. The last two are marked `review_first` in the
  catalogue, which uses all the sectors. In TOI-4692.01 the dip came 0.9 hours early.
- This is not a blind test. The rules of the catalogue were developed with these sectors in view, so the real test may do worse.
- It also uncovered a crash when no measurement lies near a predicted transit. It was fixed before publishing (see
  `PROGRESS.md`, decision 22).

Rows: `rehearsal.csv`. Summary: `rehearsal.json`.

## Run it

```bash
lost-transits fetch --snapshot
lost-transits blind-test              # downloads the new sectors that exist and writes results.csv and results.json
lost-transits blind-test --rehearse   # the rehearsal; needs the light curves of the catalogue
```

## Deviations

None so far.
