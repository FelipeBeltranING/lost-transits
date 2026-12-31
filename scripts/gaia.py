"""Ask the Gaia DR4 archive which stars of the catalogue have a companion; write data/gaia_dr4.csv.

Run from the repository root: python scripts/gaia.py [folder for the answers of the archive]
The archive is often busy, so each answer is kept in that folder and the script can be resumed.
"""

import io
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

from lost_transits import gaia

URL = "https://gea.esac.esa.int/tap-server/tap/sync"
SPECTRO = ["SB1", "SB2", "AstroSpectroSB1", "AstroSpectroSB2"]
ID = {"source_id": str}


def ask(sql, tries=20):
    form = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                   "QUERY": sql}).encode()
    for _ in range(tries):
        try:
            text = urllib.request.urlopen(URL, form, timeout=150).read().decode()
            if not text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(text), dtype=ID)
        except urllib.error.HTTPError as err:
            if err.code == 400:
                raise
        except OSError:
            pass
        time.sleep(15)
    raise SystemExit("the Gaia archive does not answer; run again later")


def cached(folder, name, queries):
    f = folder / f"{name}.csv"
    if not f.exists():
        parts = [p for p in map(ask, queries) if len(p)]
        (pd.concat(parts) if parts else pd.DataFrame({"source_id": []})).to_csv(f, index=False)
    return pd.read_csv(f, dtype=ID)


def identify(stars, folder):
    """Gaia source of each star: within 2 arcsec after proper motion, and 1 mag of similar band."""
    def cone(b):
        near = " OR ".join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.7f},{r.dec:.7f},"
                           "0.0042))" for r in b.itertuples())
        return ("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag "
                f"FROM gaiadr4.gaia_source WHERE {near}")
    g = cached(folder, "cone", [cone(stars[a:a + 40]) for a in range(0, len(stars), 40)])
    out = {}
    for r in stars.itertuples():
        k = np.cos(np.radians(r.dec))
        dra = (g.ra - r.ra + 180) % 360 - 180
        d = g[(np.abs(g.dec - r.dec) < 0.005) & (np.abs(dra) * k < 0.005)]
        sep = np.full(len(d), np.inf)
        for year in (2000, 2015.5, 2016):  # the TESS Input Catalog mixes epochs
            dt = (year - 2017.5) / 1000
            sep = np.minimum(sep, np.hypot(dra[d.index] * k * 3600 + d.pmra.fillna(0) * dt,
                                           (d.dec - r.dec) * 3600 + d.pmdec.fillna(0) * dt))
        mag = d.phot_rp_mean_mag.fillna(d.phot_g_mean_mag - 0.5) - r.st_tmag
        ok = (sep < 2) & (mag.abs() < 1)
        if ok.any():
            out[r.tid] = d.source_id[sep[ok].idxmin()]
    return pd.Series(out)


def main():
    folder = Path(sys.argv[1] if len(sys.argv) > 1 else "data/raw/gaia")
    folder.mkdir(parents=True, exist_ok=True)
    c = pd.read_csv("catalog.csv", dtype={"toi": str})
    source = identify(c.drop_duplicates("tid")[["tid", "ra", "dec", "st_tmag"]], folder)
    c["gaia_dr4_id"] = c.tid.map(source)
    ids = sorted(source)

    def table(name):
        parts = [",".join(ids[a:a + 400]) for a in range(0, len(ids), 400)]
        return cached(folder, name, [f"SELECT * FROM gaiadr4.{name} WHERE source_id IN ({x})"
                                     for x in parts])
    orbit = pd.concat([table("nss_two_body_orbit"), table("nss_two_body_orbit_supp")])
    several = pd.concat([table("nss_multiple_orbits"), table("nss_multiple_orbits_supp")])
    bent = pd.concat([table("nss_acceleration_astro"), table("nss_acceleration_astro_supp"),
                      table("nss_non_linear_spectro")])

    j = c.merge(orbit, left_on="gaia_dr4_id", right_on="source_id", suffixes=("", "_gaia"))
    j["p"] = j.new_period.fillna(j.pl_orbper)
    j["multiple"] = gaia.multiple(j.period, j.period_error, j.p)
    j["spectro"] = j.solution_type.isin(SPECTRO)
    same = j[j.multiple.notna() & j.spectro].sort_values(  # orbits with astrometry come first
        "solution_type").drop_duplicates("toi").copy()
    toi = pd.read_csv("data/raw/toi.csv", comment="#", dtype={"toi": str}).set_index("toi")
    r, logg = same.toi.map(toi.st_rad), same.toi.map(toi.st_logg)
    m1 = 10**logg / 27400 * r**2  # Msun, from gravity and radius
    m1 = m1.where(m1.between(0.2, 4), 1.0)
    same["mass"] = gaia.companion_mass(same.semi_amplitude_primary, same.period,
                                       same.eccentricity, m1)
    low = gaia.companion_mass((same.semi_amplitude_primary - 2 * same.semi_amplitude_primary_error),
                              same.period, same.eccentricity, m1)

    # an astrometric orbit at the transit period is not used: photocentres move too little there
    other = set(j.toi[j.multiple.isna()]) | set(c.toi[c.gaia_dr4_id.isin(several.source_id)])
    c["gaia_companion"] = np.select(
        [c.toi.isin(same.toi), c.toi.isin(other), c.gaia_dr4_id.isin(bent.source_id)],
        gaia.KINDS, "")
    c["gaia_companion_msun"] = c.toi.map(same.set_index("toi").mass).round(2)
    # the name in full: as a bare number, many programs would round it
    c["gaia_dr4_id"] = "Gaia DR4 " + c.gaia_dr4_id
    c[["toi", *gaia.COLUMNS]].to_csv(
        gaia.FILE, index=False, lineterminator="\n")

    # checks: the hour of the transit, chance matches, planets already confirmed
    t0 = same.new_t0_bjd.fillna(same.pl_tranmid)
    # the transits give the better period to go from 2017.5 to the epoch of the ephemeris
    args = same.p * same.multiple, same.t_periastron, same.eccentricity, same.arg_periastron, t0
    near = [np.abs(gaia.eclipse_phase(*args, behind=b)) for b in (False, True)]
    err = np.hypot(same.semi_amplitude_primary_error / same.semi_amplitude_primary / 4.44,
                   same.eccentricity_error / np.pi)
    rng, spec = np.random.default_rng(0), j[j.spectro].drop_duplicates("toi")
    periods = c.new_period.fillna(c.pl_orbper).to_numpy()
    chance = [np.isfinite(gaia.multiple(spec.period.to_numpy(), spec.period_error.to_numpy(),
                                        rng.choice(periods, len(spec)))).sum() for _ in range(2000)]
    good = c.tfopwg_disp.isin(["CP", "KP"])
    irregular = c["flags"].fillna("").str.contains("nonlinear_times")
    fine, has = c.status.eq("recovered") & ~irregular, c.gaia_companion.isin(gaia.KINDS[1:])
    s = {"stars": int(c.tid.nunique()), "identified": len(source),
         "transit_period": len(same), "companion_in_front": int((near[0] < 4 * err).sum()),
         "companion_behind": int(((near[1] < 4 * err) & (near[0] >= 4 * err)).sum()),
         "chance_matches_mean": round(float(np.mean(chance)), 2),
         "chance_matches_max": int(max(chance)), "spectroscopic_orbits": len(spec),
         "smallest_mass_msun": round(float(same.mass.min()), 3),
         "smallest_mass_2sigma_msun": round(float(np.min(low)), 3),
         "confirmed_or_known": int(good.sum()),
         "confirmed_or_known_at_transit_period": int((good & c.toi.isin(same.toi)).sum()),
         "irregular": int(irregular.sum()), "irregular_with_other_companion": int(
             (irregular & has).sum()),
         "regular": int(fine.sum()), "regular_with_other_companion": int((fine & has).sum())}
    Path("results/gaia_dr4.json").write_text(json.dumps(s, indent=2) + "\n")
    print(json.dumps(s, indent=2))


if __name__ == "__main__":
    main()
