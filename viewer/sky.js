"use strict";
// Positions of the Sun, the Moon and the stars, and the chance of seeing a transit. No page code here,
// so that tests/test_planner.py can compare it with astropy. Angles in radians, times in days.
const RAD = Math.PI / 180, YEAR = 365.25, J2000 = 2451545;
const mod = (x, m) => ((x % m) + m) % m;

function sun(jd) {                       // Astronomical Almanac, low precision: 0.01 deg
  const n = jd - J2000, g = (357.528 + .9856003 * n) * RAD, e = (23.439 - 4e-7 * n) * RAD;
  const l = (280.46 + .9856474 * n + 1.915 * Math.sin(g) + .02 * Math.sin(2 * g)) * RAD;
  return { ra: Math.atan2(Math.cos(e) * Math.sin(l), Math.cos(l)), dec: Math.asin(Math.sin(e) * Math.sin(l)),
    au: 1.00014 - .01671 * Math.cos(g) - .00014 * Math.cos(2 * g), lon: l };
}
function moon(jd) {                      // same source: 0.3 deg, seen from the centre of the Earth
  const t = (jd - J2000) / 36525, s = (a, b) => Math.sin((a + b * t) * RAD), e = 23.439 * RAD;
  const l = (218.32 + 481267.881 * t + 6.29 * s(135, 477198.87) - 1.27 * s(259.3, -413335.36) + .66 * s(235.7, 890534.22) +
    .21 * s(269.9, 954397.74) - .19 * s(357.5, 35999.05) - .11 * s(186.5, 966404.03)) * RAD;
  const b = (5.13 * s(93.3, 483202.02) + .28 * s(228.2, 960400.89) - .28 * s(318.3, 6003.15) - .17 * s(217.6, -407332.21)) * RAD;
  const x = Math.cos(b) * Math.cos(l), y = Math.cos(b) * Math.sin(l), z = Math.sin(b);
  const angle = Math.acos(Math.cos(b) * Math.cos(l - sun(jd).lon));
  return { ra: Math.atan2(y * Math.cos(e) - z * Math.sin(e), x), dec: Math.asin(y * Math.sin(e) + z * Math.cos(e)), lit: (1 - Math.cos(angle)) / 2 };
}
function ofDate(star, jd) {              // J2000 position in degrees -> equinox of date
  const ra = star.ra * RAD, dec = star.dec * RAD, y = (jd - J2000) / YEAR, n = 20.04 / 3600 * RAD * y;
  return { ra: ra + 46.12 / 3600 * RAD * y + n * Math.sin(ra) * Math.tan(dec), dec: dec + n * Math.cos(ra) };
}
function altitude(p, lat, lon, jd) {     // of a position of date; lat and lon in degrees, east positive
  const h = (280.46062 + 360.98564737 * (jd - J2000) + lon) * RAD - p.ra, f = lat * RAD;
  return Math.asin(Math.sin(f) * Math.sin(p.dec) + Math.cos(f) * Math.cos(p.dec) * Math.cos(h));
}
const separation = (a, b) => Math.acos(Math.min(1, Math.sin(a.dec) * Math.sin(b.dec) + Math.cos(a.dec) * Math.cos(b.dec) * Math.cos(a.ra - b.ra)));

// BJD_TDB minus JD_UTC at the Earth. The Sun stands for the barycentre, which costs a few seconds.
function bjdOffset(p, jd) {
  const s = sun(jd), toEarth = -s.au * Math.cos(separation(p, s));
  return (499.005 * toEarth + 69.184) / 86400;
}

function phi(x) {                        // normal distribution; Abramowitz and Stegun 7.1.26, 1.5e-7
  const z = Math.abs(x) / Math.SQRT2, t = 1 / (1 + .3275911 * z);
  const q = t * (.254829592 + t * (-.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))) * Math.exp(-z * z) / 2;
  return x < 0 ? q : 1 - q;
}
// Mid-transits that can matter between a and b (UTC), with their common error in days
function centres(e, shift, a, b) {
  const n = ((a + b) / 2 + shift - e.t0) / e.p;
  const s = Math.max(1e-5, Math.sqrt(Math.max(0, e.et0 ** 2 + (n * e.ep) ** 2 + 2 * n * e.cov)));
  const out = [];
  for (let k = Math.ceil((a + shift - 5 * s - e.t0) / e.p); e.t0 + k * e.p <= b + shift + 5 * s; k++) out.push(e.t0 + k * e.p - shift);
  return { s, at: out };
}
// Probability that the planet is in front of the star at time t; dur in days
const inTransit = (c, dur, t) => Math.min(1, c.at.reduce((v, m) => v + phi((t + dur / 2 - m) / c.s) - phi((t - dur / 2 - m) / c.s), 0));
// Probability that a whole transit falls inside one of the intervals
const wholeTransit = (c, dur, spans) => Math.min(1, spans.reduce((v, [a, b]) => b - a <= dur ? v :
  v + c.at.reduce((w, m) => w + phi((b - dur / 2 - m) / c.s) - phi((a + dur / 2 - m) / c.s), 0), 0));

// The dark hours of one night and the part of them in which the star is high enough
const DARK = -12 * RAD, HIGH = 30 * RAD, STEP = 2 / 1440;
const noon = (day, lon) => day - lon / 360;            // day: JD of 12:00 UT on that date
function spans(test, a, b) {
  const out = []; let from = null;
  for (let t = a; t <= b; t += STEP) {
    if (test(t)) from ??= t;
    else if (from != null) { out.push([from, t - STEP]); from = null; }
  }
  if (from != null) out.push([from, b]);
  return out;
}
function darkness(day, lat, lon) {
  const a = noon(day, lon), s0 = sun(a), s1 = sun(a + 1), w = mod(s1.ra - s0.ra, 2 * Math.PI);
  return spans(t => altitude({ ra: s0.ra + w * (t - a), dec: s0.dec + (s1.dec - s0.dec) * (t - a) }, lat, lon, t) < DARK, a, a + 1);
}
const visible = (p, dark, lat, lon) => dark.flatMap(([a, b]) => spans(t => altitude(p, lat, lon, t) > HIGH, a, b)).filter(([a, b]) => b > a);

// Rough noise of one transit, in ppm. Photons: 1.5e6 per second and cm2 at Tmag 0, 40% of them detected.
// Scintillation: Young (1967) at airmass 1.3. Two assumptions of ours: real images are twice as noisy as
// that, and calibration leaves 300 ppm behind.
const REAL = 2, FLOOR = 300;
function strength(o, cm, height = 0) {   // depth over noise
  const s = o.dur * 3600, area = Math.PI * cm * cm / 4;
  const photons = 1e6 / Math.sqrt(1.5e6 * 10 ** (-.4 * o.tmag) * area * .4 * s);
  const air = 1e6 * .09 * cm ** (-2 / 3) * 1.3 ** 1.75 * Math.exp(-height / 8000) / Math.sqrt(2 * s);
  return o.depth / Math.sqrt(2 * REAL ** 2 * (photons ** 2 + air ** 2) + FLOOR ** 2);
}

if (typeof module !== "undefined") module.exports = { sun, moon, ofDate, altitude, separation, bjdOffset, centres, inTransit, wholeTransit, darkness, visible, strength, RAD };
