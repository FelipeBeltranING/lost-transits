"""Write viewer/places.json, the places known to the observation planner.

Observatories come from the site list of astropy, towns from zone.tab of the IANA time zone database
(public domain, one town per time zone). Run it from the root of the repository.
"""

import json
import re
from importlib.resources import files

from astropy.coordinates import EarthLocation

SITES = [
    ("Cerro Tololo", "cerro tololo interamerican observatory", "America/Santiago"),
    ("La Silla", "la silla observatory", "America/Santiago"),
    ("Paranal", "paranal observatory", "America/Santiago"),
    ("Las Campanas", "las campanas observatory", "America/Santiago"),
    ("Sutherland (SAAO)", "SAAO", "Africa/Johannesburg"),
    ("Siding Spring", "siding spring observatory", "Australia/Sydney"),
    ("McDonald", "mcdonald observatory", "America/Chicago"),
    ("Kitt Peak", "kitt peak", "America/Phoenix"),
    ("Palomar", "palomar", "America/Los_Angeles"),
    ("Mauna Kea", "keck", "Pacific/Honolulu"),
    ("Haleakala", "haleakala", "Pacific/Honolulu"),
    ("Roque de los Muchachos", "roque de los muchachos", "Atlantic/Canary"),
    ("Teide", "observatorio del teide", "Atlantic/Canary"),
    ("Calar Alto", "observatorio de calar alto", "Europe/Madrid"),
    ("San Pedro Mártir", "observatorio astronomico nacional, san pedro martir",
     "America/Tijuana"),
]

# zone.tab is plain ASCII
SPELLING = {"Asuncion": "Asunción", "Bogota": "Bogotá", "Cancun": "Cancún", "Cordoba": "Córdoba",
            "Ciudad Juarez": "Ciudad Juárez", "Mazatlan": "Mazatlán", "Merida": "Mérida",
            "Sao Paulo": "São Paulo", "Tucuman": "Tucumán"}


def degrees(s):
    """+DDMM, +DDDMM, +DDMMSS or +DDDMMSS."""
    n = len(s) - 1
    d = 2 if n in (4, 6) else 3
    v = int(s[1:1 + d]) + int(s[1 + d:3 + d]) / 60 + int(s[3 + d:] or 0) / 3600
    return round(-v if s[0] == "-" else v, 2)


out = []
for name, key, zone in SITES:
    e = EarthLocation.of_site(key)
    out.append([name, "", round(float(e.lat.deg), 3), round(float(e.lon.deg), 3), zone,
                round(float(e.height.to_value("m")))])
for line in (files("tzdata") / "zoneinfo/zone.tab").read_text(encoding="utf-8").splitlines():
    if line and line[0] != "#":
        country, where, zone = line.split("\t")[:3]
        lat, lon = re.fullmatch(r"([+-]\d+)([+-]\d+)", where).groups()
        town = zone.split("/")[-1].replace("_", " ")
        out.append([SPELLING.get(town, town), country, degrees(lat), degrees(lon), zone,
                    0])
with open("viewer/places.json", "w", encoding="utf-8", newline="\n") as f:
    f.write("[\n" + ",\n".join(json.dumps(x, ensure_ascii=False, separators=(",", ":"))
                               for x in out) + "\n]\n")
