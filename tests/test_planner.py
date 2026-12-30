"""The sky of the planner (viewer/sky.js) against astropy. Needs Node, which GitHub provides."""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[1]
pytestmark = pytest.mark.skipif(not shutil.which("node"), reason="needs Node")


def js(code, data=None):
    head = f"const S=require({json.dumps(str(ROOT / 'viewer/sky.js'))}), D={json.dumps(data)};"
    r = subprocess.run(["node", "-e", f"{head}console.log(JSON.stringify({code}))"],
                       capture_output=True, text=True, check=True)
    return json.loads(r.stdout)


@pytest.fixture(scope="module")
def sky():
    from astropy import units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body
    from astropy.time import Time
    from astropy.utils import iers
    rng = np.random.default_rng(1)
    n = 60
    jd = 2461400 + rng.uniform(0, 1500, n)
    ra, dec = rng.uniform(0, 360, n), np.degrees(np.arcsin(rng.uniform(-.98, .98, n)))
    lat, lon = rng.uniform(-60, 60, n), rng.uniform(-180, 180, n)
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("iers_degraded_accuracy",
                                                                       "ignore"):
        where = EarthLocation(lon * u.deg, lat * u.deg)
        t = Time(jd, format="jd", scale="utc", location=where)
        star = SkyCoord(ra * u.deg, dec * u.deg)
        frame = AltAz(obstime=t, location=where)
        sun, moon = get_body("sun", t), get_body("moon", t)
        bjd = (t.tdb + t.light_travel_time(star, ephemeris="builtin")).jd
        lit = (1 - np.cos(sun.separation(moon, origin_mismatch="ignore").rad)) / 2
        out = {"star": star.transform_to(frame).alt.deg, "sun": sun.transform_to(frame).alt.deg,
               "moon": moon.separation(star, origin_mismatch="ignore").deg, "lit": lit,
               "offset": (bjd - jd) * 86400}
    data = [dict(zip(("jd", "ra", "dec", "lat", "lon"), map(float, x), strict=True))
            for x in zip(jd, ra, dec, lat, lon, strict=True)]
    return data, out


def test_positions_and_times_agree_with_astropy(sky):
    data, ref = sky
    got = js("""D.map(d=>{const p=S.ofDate(d,d.jd),m=S.moon(d.jd);return {
        star:S.altitude(p,d.lat,d.lon,d.jd)/S.RAD,
        sun:S.altitude(S.sun(d.jd),d.lat,d.lon,d.jd)/S.RAD,
        moon:S.separation(p,m)/S.RAD, lit:m.lit, offset:S.bjdOffset(p,d.jd)*86400}})""", data)
    for key, limit in {"star": .05, "sun": .05, "moon": 1.6, "lit": .02, "offset": 8}.items():
        assert np.abs([g[key] for g in got] - ref[key]).max() < limit, key


E = {"t0": 2461000.0, "p": 5.0, "et0": 0.0, "ep": 0.0, "cov": 0}


def test_an_exact_transit_is_certain_inside_the_window_and_impossible_outside():
    code = "[[2461009.9,2461010.1],[2461010.02,2461010.3],[2461011,2461012]].map(w=>" \
        "S.wholeTransit(S.centres(D,0,...w),.1,[w]))"
    assert js(code, E) == pytest.approx([1, 0, 0], abs=1e-6)


def test_chance_agrees_with_a_simulation():
    e = {**E, "et0": 0.05, "ep": 0.003, "cov": 1e-5}
    a, b, dur, rng = 2461100.05, 2461100.35, 0.1, np.random.default_rng(2)
    s = np.sqrt(e["et0"] ** 2 + (20.04 * e["ep"]) ** 2 + 2 * 20.04 * e["cov"])
    mid = 2461100 + rng.normal(0, s, 400_000)
    seen = ((mid - dur / 2 > a) & (mid + dur / 2 < b)).mean()
    w = [a, b]
    assert js(f"S.wholeTransit(S.centres(D,0,{a},{b}),{dur},[{w}])", e) == pytest.approx(
        seen, abs=.005)
    inside = (np.abs(mid - 2461100.1) < dur / 2).mean()
    assert js(f"S.inTransit(S.centres(D,0,{a},{b}),{dur},2461100.1)", e) == pytest.approx(
        inside, abs=.005)


def test_an_unknown_phase_gives_the_share_of_the_orbit_covered():
    e = {**E, "et0": 40.0}
    # mid-transit must fall in 0.4 - 0.1 days out of a period of 5
    got = js("S.wholeTransit(S.centres(D,0,2461100,2461100.4),.1,[[2461100,2461100.4]])", e)
    assert got == pytest.approx(0.3 / 5, rel=.02)


def test_nights():
    # longer in winter than in summer, and none at a high latitude in June
    h = js("[[2461396,40],[2461578,40],[2461578,65]].map(([d,f])=>"
           "S.darkness(d,f,0).reduce((v,[a,b])=>v+b-a,0)*24)")
    assert h[0] == pytest.approx(12.4, abs=.4) and h[1] == pytest.approx(6.6, abs=.4) and h[2] == 0


def test_a_bigger_telescope_sees_more():
    o = {"dur": 2, "tmag": 12, "depth": 5000}
    s = js("[10,40,200].map(c=>S.strength(D,c))", o)
    assert s[0] < s[1] < s[2] < 5000 / 300
