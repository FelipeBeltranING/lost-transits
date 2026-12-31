# Companion stars seen by Gaia DR4

Gaia DR4 (December 2026) measures how the velocity and the position of many stars change with time. `scripts/gaia.py` looks for the stars of
the catalogue in its tables of double stars and writes `data/gaia_dr4.csv`.

| `gaia_companion` | Meaning |
|---|---|
| `transit_period` | The velocity of the star repeats with the period of the transits (or half or double). The object that transits is a star or a brown dwarf |
| `other_orbit` | There is an orbit with a different period: the planet candidate may belong to a double star |
| `acceleration` | The path or the velocity of the star bends, probably because of a distant companion |
| empty | Nothing in those tables. It does not mean that the star is single |

`gaia_companion_msun` is the mass of the object that transits, in solar masses, only for `transit_period`. It assumes an orbit seen edge-on
and the radius and gravity of the TOI table for the star (1 solar mass if they are missing or absurd), so take it as an estimate.
For comparison, a planet has less than about 0.012.

## How stars and periods are matched

- Star: within 2 arcsec after proper motion and within 1 magnitude (Gaia RP against TESS). One of the 1,229 stars has no match.
- Period: equal within 0.3%, or 3 errors if that is more. Only orbits with measured velocities count (`SB1`, `SB2`, `AstroSpectroSB1`,
  `AstroSpectroSB2`). Purely astrometric orbits at the transit period are ignored.
- The numbers of the checks are in `results/gaia_dr4.json`: matches expected by chance, agreement of the time of the transit with the orbit,
  and planets already confirmed.

## What it does not do

- It changes neither `action` nor any ephemeris: the time of an eclipse is as useful as that of a transit to whoever wants to observe it.
- It does not touch the blind test. Its objects and predictions stay as they were frozen.
- The orbits are Gaia's, not ours. We only connect them with the transits. Some of these objects were already known or suspected to be
  double; see `exofop_comment`.
- Other people have used the dated velocities of Gaia DR4 on TOIs: Badul (2026, [Zenodo](https://zenodo.org/records/24969301)) reports 26
  that are not planets, among them TOI-3232 and TOI-4196, which are in our catalogue and not in the tables used here.

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia
Data Processing and Analysis Consortium (DPAC). Credit: ESA/Gaia/DPAC.
