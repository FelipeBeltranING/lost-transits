# How the planner computes its numbers

The [planner](https://felipebeltraning.github.io/lost-transits/plan.html) takes a place, a telescope and a night, and says which transits
can be looked for. Everything runs in the browser: the place is not sent anywhere. The code is in
[`viewer/sky.js`](../viewer/sky.js).

**Ephemeris.** The one the catalogue recommends: ours, the published one, or the TOI table when there is nothing better. The error on
the night is `sigma^2 = sigma_T0^2 + (n sigma_P)^2 + 2 n cov(T0, P)`.

**Observable.** Sun below -12 degrees and star above 30 degrees.

**Chance.** Probability that a whole transit, from first to last contact, falls inside the observable hours. The time of mid-transit is taken as normal with
the error above, and every orbit that can matter is added. The chance assumes that the signal and its period are right. It does
not include the weather, nor the time needed before and after the transit to measure the star alone.

- When the error is much shorter than the night, the chance is close to 0 or 100%.
- When it is longer than the orbit, the time is unknown and the chance tends to the share of the orbit that is covered.
- "Uncertain period" means that several periods fit the TESS data equally well, so there may be no transit that night.

**Signal.** Depth divided by the noise of one transit: photons, scintillation at airmass 1.3 (Young 1967) and a floor. Three assumptions are
ours: 40% of the photons are detected, real images are twice as noisy as the theory, and 300 ppm remain after calibration.
Five or more is "should show well", three to five "should just show", less "too weak". It ignores nearby stars and the brightness of
the sky, so take it as a first filter.

**Accuracy.** `tests/test_planner.py` compares the code with astropy at 60 random places, stars and dates between 2026 and 2031:

| Quantity | Largest difference allowed |
|---|---|
| Altitude of the star and the Sun | 0.05 degrees |
| Barycentric to clock time | 8 seconds |
| Distance to the Moon, seen from the ground | 1.6 degrees |

**Places.** Observatories come from the site list of astropy, towns from the IANA time zone database, one per time zone. For any other place, use
"Use my location" or type its coordinates. `python scripts/places.py` writes the list again.
