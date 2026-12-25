# Brief for reviewing a block of fits

1. Run `lost-transits fit FIRST LAST --workers N` (it resumes; one JSON per object in
   `results/fits/`). Statuses are defined in `src/lost_transits/process.py`.
2. For every object read its JSON: `search`, `fit.sector_oc`, `fit.linearity`,
   `n_windows_rejected`, `snr_without_strongest`, `depth_p`, convergence numbers, and
   `snr_inverted` against `search.snr`.
3. Report, without editing code or results: counts per status; every `error`; every
   `recovered` object that looks wrong (few transits, signal in a single sector, duration at a
   prior edge, depth far from the catalogue, sectors off the line by more than 4 sigma,
   period shift above 5 catalogue sigma); every rejected object that looks real.
