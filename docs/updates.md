# How the catalogue stays up to date

Every Tuesday a [GitHub workflow](../.github/workflows/update.yml) asks MAST whether TESS has published new light curves for any star of
the catalogue. If it has, it refits those objects, rebuilds the catalogue, the report and the viewer in the branch `catalogue-update`, and
opens an issue that says what changed. **Nothing changes in the published catalogue until a person merges that branch.**

- The method is that of the original catalogue: each object starts again from the TOI table and uses every sector. An updated result does not
  depend on the previous one.
- A star whose download or fit fails keeps its previous result and is tried again the next week.
- The issue lists first the objects that no longer have a safe ephemeris, and those whose transit moved by more than 3 times the expected
  error, already widened by 1.4.
- Every change is added to `updates/changes.csv`.
- The blind test is separate. Its predictions and rules were frozen in version 1.2.0 and this process never reads or writes them.

To do the same on your computer:

```bash
lost-transits fetch --snapshot
lost-transits update --check   # only says how many stars have new sectors
lost-transits update
```

GitHub switches off scheduled workflows in repositories without activity for 60 days. They can be started again from the Actions tab.
