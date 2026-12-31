# lost-transits

[![tests](https://github.com/FelipeBeltranING/lost-transits/actions/workflows/tests.yml/badge.svg)](https://github.com/FelipeBeltranING/lost-transits/actions/workflows/tests.yml)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)](pyproject.toml)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25645509-blue)](https://doi.org/10.5281/zenodo.25645509)

**Which TESS planet candidates will have lost their transit by 1 January 2030, and which should be observed first?**

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/example_dark.png">
  <img alt="Light curve of TOI-2601.01: the transit happens hours before the time predicted by the TOI table" src="figures/example.png">
</picture>

Every planet candidate has a predicted time for its next transit. The error of that prediction grows with each
orbit, until a telescope pointed at the right star looks at the wrong hour. We call a transit **lost** when the
1-sigma error of its time is larger than half its duration.

**[Open the viewer](https://felipebeltraning.github.io/lost-transits/)**: search any of the 1,242 objects and see its
transit move from the time in the table to the corrected one. In English and Spanish.

## Answer

**1,331 of 6,575 objects (20.2%) will be lost on 1 January 2030**, according to the NASA Exoplanet Archive
table of 2026-12-25. We refitted the 1,242 that can be ranked, using every TESS sector available. Most need no telescope:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/outcome_dark.png">
  <img alt="827 objects fixed here with archival TESS data, 152 to observe again, 214 to check by hand first, 49 already fixed in the literature" src="figures/outcome.png">
</picture>

First in line for new observations:

| | TOI | Radius (Earth) | TESS magnitude | Error in 2030 / half duration | TESS returns |
|---|---|---|---|---|---|
| 1 | 2495.01 | 1.9 | 12.2 | 36 | 2026-12 |
| 2 | 5629.01 | 3.9 | 10.5 | 55 | not planned |
| 3 | 5955.01 | 1.7 | 10.3 | 17 | not planned |
| 4 | 1802.01 | 2.5 | 11.1 | 17 | not planned |
| 5 | 5783.01 | 2.8 | 9.1 | 14 | 2028-07 |

**88 of the 152 most need another telescope**: TESS does not plan to look at them again before September 2028. It should
return to 50 by September 2027 and to 14 more in the following year, which may be enough for some. In the
[viewer](https://felipebeltraning.github.io/lost-transits/), choose "Observe again" and tick the box to see only the 88. The plan is provisional.

**[Open the planner](https://felipebeltraning.github.io/lost-transits/plan.html)** to see which of them you can look for tonight from your place and with
your telescope, and with what chance. [How it is computed](docs/planner.md).

The order weighs urgency, small radius, a bright star and transit depth. The weights are a choice: preferring large
planets changes almost the whole top 100. [All 152 are in the catalogue](catalog.csv).

<details>
<summary>How the 6,721 objects divide</summary>

| | Objects |
|---|---|
| Candidates and planets examined (PC, APC, CP, KP) | 6,721 |
| Not evaluable: missing or zero inputs, never filled in | 111 |
| Implausible inputs, counted apart | 35 |
| **Lost in 2030** | **1,331 of 6,575 (20.2%)** |
| Lost, but without a usable radius: listed in `results/unranked.csv` | 89 |
| Ranked and refitted | 1,242 |
| Safe again with our new ephemeris | 827 (655 had no usable published one) |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/threshold_dark.png">
  <img alt="Timing error in 2030 against half the transit duration, for every object" src="figures/threshold.png">
</picture>

</details>

## Use the catalogue

[`catalog.csv`](catalog.csv) has one row per ranked object. Start with the column `action`
([guide to all columns](docs/catalog-columns.md)):

| Action | Meaning |
|---|---|
| `use_new_ephemeris` | Our refit is safe for 2030, even with errors 1.4 times larger |
| `use_published_ephemeris` | The TOI table is out of date, the literature is not. See `lit_name`, `lit_reference` |
| `observe` | Needs new transits. `observe_order` gives the priority |
| `review_first` | No clean linear signal, or known timing variations. Read `status` and `flags` before asking for telescope time |

Next transit of an object, with its error:

```python
import math
import pandas as pd

row = pd.read_csv("catalog.csv", dtype={"toi": str}).set_index("toi").loc["2601.01"]
now = 2461500.0  # BJD in TDB

n = math.ceil((now - row.new_t0_bjd) / row.new_period)
time = row.new_t0_bjd + n * row.new_period
error = math.sqrt(row.new_t0_err**2 + (n * row.new_period_err)**2 + 2 * n * row.cov_t0_period)
print(f"{time:.4f} +/- {error * 1440:.1f} min")
```

## How far to trust it

| Check | Result |
|---|---|
| Injected transits, rules frozen beforehand | 1 of 155 accepted ephemerides wrong by more than 5 quoted errors |
| Searches where there is no planet | 1 of 1,145 accepted |
| Ten confirmed planets | 9 recovered, 1 flagged as ambiguous. Three of the 9 differ from their reference by about 2.5 sigma or more |
| Refitted without the data after September 2025, then checked against them | 235 of 240 transits where our method put them; the TOI table got 97 |
| Independent review | Two rounds by separate AI agents with their own code; [their findings](report/report.md#9-independent-review) were corrected |

**The catalogue follows TESS.** Every week it looks for new light curves, refits those objects and proposes the changes, which a person
reviews before they are published. [How it works](docs/updates.md).

**A blind test is under way.** TESS should observe 267 of the 827 objects corrected in version 1.1.1 again by September 2027. The predictions, the rules and what would
count as failure were [published before the data](blindtest/PROTOCOL.md).

- A recovered signal is not a confirmed planet. In 67 objects, 31 of them with a new ephemeris, the TESS team's own comment
  on ExoFOP mentions a possible binary star, irregular transits or a doubtful period. See `exofop_caution` and `exofop_comment`.
- **46 objects are almost certainly not planets**: Gaia DR4 sees their star move with the period of the transits, pulled by another star or a
  brown dwarf. 34 of them have a new ephemeris, still right for the eclipse. See `gaia_companion` and [how it was done](docs/gaia.md).
- The ephemerides are linear. Planets with timing variations are flagged, not modelled.
- The loss criterion and the idea of ranking stale TESS ephemerides are not new: see Zellem et al. (2020) and the
  [related work](report/report.md#7-related-work-and-what-is-not-new).

The **[report](report/report.md)** has the method, the validation, the limitations and the references.

## Reproduce

Python 3.11 or later:

```bash
git clone https://github.com/FelipeBeltranING/lost-transits
cd lost-transits
pip install -e ".[dev]"
pytest
```

```bash
lost-transits fetch --snapshot        # tables of 2026-12-25; without the flag, today's tables
lost-transits rank                    # propagation, classification, ranking, sensitivity
lost-transits validate                # ten confirmed planets
lost-transits validate --extended     # further Kepler planets
lost-transits fit 1 100               # any range of ranks; downloads what it needs and resumes
lost-transits fit 1 1242 --retry not_converged --max-steps 40000
lost-transits vet                     # absent transits, odd-even depths
lost-transits calibrate 101 300 --start 20
lost-transits null-test 1 300
lost-transits schedule                # when TESS returns to each object; needs pip install -e ".[schedule]"
python scripts/gaia.py                # companion stars in Gaia DR4; the archive is often busy
lost-transits catalog
lost-transits figures
lost-transits report
lost-transits blind-test              # compares the predictions with the sectors published since
lost-transits update                  # refits the objects with new TESS sectors and rebuilds all of the above
lost-transits viewer-data             # light curves of the web viewer; needs the downloaded data
```

`lost-transits view` opens the viewer from your copy, without uploading anything.

`rank` takes seconds. The full refit needs about 1 GB of light curves and several hours on a laptop; use
`--workers` to match your cores. Per-object results, with every diagnostic, are in `results/fits/`, so `catalog`,
`figures` and `report` work without refitting. MCMC chains are not stored in git.

## Layout

```
src/lost_transits/   package (timesys.py is the only place that converts between BJD and BTJD)
tests/               unit tests and end-to-end fits on synthetic light curves
data/                dated input tables and their hashes
results/             ranking, fits, validation, injections
blindtest/           rules and frozen predictions of the test with new sectors
report/  figures/    the article and its plots
viewer/              the web page and its data (plain HTML and JavaScript, no build step)
docs/                literature notes, column guide, planner method, updates, Gaia companions, instructions given to the reviewers
PROGRESS.md          log of decisions
```

## Cite and licence

To cite this work, use the "Cite this repository" button on GitHub ([CITATION.cff](CITATION.cff)) or the DOI
[10.5281/zenodo.25645509](https://doi.org/10.5281/zenodo.25645509), which always leads to the latest version on Zenodo. The code is under the
[MIT licence](LICENSE). The data come from the NASA Exoplanet Archive, MAST (TESS) and ExoClock: cite them too if you use
the catalogue.
