# Columns of catalog.csv

One row per ranked lost object. Times are BJD_TDB in days. Empty cells mean "not available", never zero.
Corrected ephemerides are given only when `status` is `recovered`.

| Column | Meaning |
|---|---|
| `rank`, `score`, `s_*` | Priority, total score and its four components (0 to 1) |
| `top100_frequency` | Fraction of 5,000 random weightings in which the object stays in the top 100 |
| `toi`, `tid`, `ctoi_alias`, `tfopwg_disp` | TOI number, TIC number, alias and disposition (PC, APC, CP, KP) |
| `action`, `observe_order` | What to do, and the order among the objects that need observations |
| `status` | Outcome of the refit; see Section 5.4 of the report |
| `flags` | Reasons for caution: `missing_transits`, `odd_even_depths`, `signal_at_half_phase` (half the period, or a secondary eclipse), `nonlinear_times`, `large_period_shift`, `duration_mismatch`, `noise_as_strong`, `ttv` (archive flag), `published_conflict`, `published_period_differs` |
| `loss_ratio` | sigma_T / (duration/2) on 2030-01-01 from the TOI table; lost above 1 |
| `loss_ratio_new`, `loss_ratio_safe` | The same after the refit; and with errors 1.4 times larger and the shorter of the catalogue and fitted durations |
| `newly_rescued` | Safe with our ephemeris and without a usable published one |
| `pl_*`, `st_tmag`, `ra`, `dec`, `rowupdate` | Values of the TOI table (days, BJD, hours, ppm, Earth radii, magnitudes, degrees) |
| `sig_p`, `sig_t0` | Errors of the TOI table, days; the larger of the two sides |
| `n_orbits`, `sigma_t_days`, `half_duration_days`, `phase_unconstrained` | Propagation to 2030; the last is true when sigma_T exceeds half a period |
| `new_period`, `new_t0_bjd`, `*_err`, `cov_t0_period` | Refitted linear ephemeris, 1-sigma errors, covariance in days squared |
| `t2030_bjd`, `sigma_t2030` | First transit at or after 2030-01-01 and its error in days, covariance included |
| `shift_2030_h` | Refitted minus catalogue prediction in 2030, hours |
| `period_shift_sigma` | (New minus catalogue period) / catalogue error |
| `lit_*` | Published ephemeris with the smallest 2030 error: planet, reference, period, epoch, 2030 prediction, error, ratio, conflict and TTV marks. `lit_period_factor` is not 1 when it is a multiple of the TOI period |
| `exofop_comment` | Public comment of the TESS team in ExoFOP's TOI table, copied as it is |
| `exofop_caution` | What that comment puts in doubt: `possible_binary` (EB, BEB, SB1, SB2), `false_positive`, `possible_ttv`, `period_unsure`. It does not change `action` |
| `gaia_companion`, `gaia_companion_msun`, `gaia_dr4_id` | Companion found by Gaia DR4, mass of the transiting object when it is a star, and Gaia source. `transit_period` means that it is not a planet. They do not change `action`; see [gaia.md](gaia.md) |
| `search_snr`, `delta_chi2_second_period` | Box search: signal-to-noise and margin over the next separate period |
| `n_sectors_available`, `last_sector`, `n_sectors_failed` | Data used; failed sectors had no usable cadences |
| `next_tess_sector`, `next_tess_month` | First planned sector after 109 that contains the star, and the month of its middle. Empty: none up to sector 134 (September 2028). Provisional |
| `rp_rs`, `duration_h`, `fit_snr`, `n_transits` | Fit results. The radius ratio is unreliable for grazing solutions |
| `steps`, `tau_max`, `rhat_max`, `acceptance`, `shape_converged` | Chain diagnostics. When `shape_converged` is false only the timing met the full criteria |
| `error_inflation` | Factor already applied to the errors because sectors scatter around a line |
| `snr_without_strongest`, `depth_p`, `n_windows_rejected`, `linearity_p`, `odd_even_z`, `half_phase_*` | Consistency checks |
