# lost-transits

[![tests](https://github.com/FelipeBeltranING/lost-transits/actions/workflows/tests.yml/badge.svg)](https://github.com/FelipeBeltranING/lost-transits/actions/workflows/tests.yml)

**Which TESS planet candidates will have lost their transit by 1 January 2030, and which should be observed first?**

A transit is called lost when the uncertainty of its predicted time (1 sigma) is larger than half its duration: a
telescope pointed at the predicted time could miss it. Using the NASA Exoplanet Archive table of {date}:

| | Objects |
|---|---|
| Candidates and planets examined (PC, APC, CP, KP) | {included} |
| Not evaluable (missing or zero inputs), counted apart | {unusable} |
| Implausible inputs, counted apart | {suspect} |
| **Lost in 2030** | **{lost_clean} of {clean} ({lost_pct}%)** |
| Lost, but without a usable radius: listed in `results/unranked.csv` | {unranked} |
| Ranked and refitted with all TESS sectors | {processed} |
| Safe again with our new ephemeris | {use_new} ({rescued} had no usable published one) |
| Solved by an ephemeris already published | {use_published} |
| Still need new observations | {observe} |
| Need a human look first | {review} |

![Uncertainty in 2030 against half the duration](figures/threshold.png)

- **[Report](report/report.md)**: method, validation, results, limitations and related work.
- **[catalog.csv](catalog.csv)**: ranking, action, and corrected ephemerides. [Column guide](docs/catalog-columns.md).

The loss criterion and the idea of ranking stale TESS ephemerides are not new; see Zellem et al. (2020) and
Section 7 of the report.

## Using the catalogue

Filter by `action`:

| Action | Meaning |
|---|---|
| `use_new_ephemeris` | Refit accepted and safe for 2030 even with errors 1.4 times larger. Use `new_period`, `new_t0_bjd`, `cov_t0_period` |
| `use_published_ephemeris` | The TOI table is out of date, the literature is not. See `lit_name`, `lit_reference` |
| `observe` | Needs new transits. `observe_order` gives the priority |
| `review_first` | No clean linear signal, or known timing variations. See `status` and `flags` before asking for telescope time |

Times are BJD in TDB. A recovered signal is not a confirmed planet.

## Reproduce

Python 3.11 or later:

```bash
git clone https://github.com/FelipeBeltranING/lost-transits
cd lost-transits
pip install -e ".[dev]"
pytest
```

```bash
lost-transits fetch --snapshot        # tables of {date}; without the flag, today's tables
lost-transits rank                    # propagation, classification, ranking, sensitivity
lost-transits validate                # ten confirmed planets
lost-transits validate --extended     # further Kepler planets
lost-transits fit 1 100               # any range of ranks; downloads what it needs and resumes
lost-transits fit 1 1242 --retry not_converged --max-steps 40000
lost-transits vet                     # absent transits, odd-even depths
lost-transits calibrate 101 300 --start 20
lost-transits null-test 1 300
lost-transits catalog
lost-transits figures
lost-transits report
```

`rank` takes seconds. The full refit needs about 1 GB of light curves and several hours on a laptop; use
`--workers` to match your cores. Per-object results, with every diagnostic, are in `results/fits/`, so the last
three commands work without refitting. MCMC chains are not stored in git.

## Layout

```
src/lost_transits/   package (timesys.py is the only place that converts between BJD and BTJD)
tests/               unit tests and end-to-end fits on synthetic light curves
data/                dated input tables and their hashes
results/             ranking, fits, validation, injections
report/  figures/    the article and its plots
docs/                literature notes, column guide, instructions given to the reviewers
PROGRESS.md          log of decisions
```

## Licence

MIT for the code. Data come from the NASA Exoplanet Archive, MAST (TESS) and ExoClock; cite them if you use the catalogue.
