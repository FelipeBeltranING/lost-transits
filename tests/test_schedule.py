from pathlib import Path

import pandas as pd

from lost_transits import schedule

ROOT = Path(__file__).parents[1]


def test_stars_without_a_future_sector_stay_empty(tmp_path, monkeypatch):
    f = tmp_path / "s.csv"
    f.write_text("tid,next_tess_sector,next_tess_month,tess_sectors\n7,116,2027-04,116 133\n")
    monkeypatch.setattr(schedule, "FILE", f)
    c = schedule.add(pd.DataFrame({"tid": [7, 8]}))
    assert c.next_tess_sector[0] == 116 and c.next_tess_month[0] == "2027-04"
    assert c.next_tess_sector.isna()[1] and pd.isna(c.next_tess_month[1])


def test_catalogue_and_blind_test_agree_on_the_objects_to_be_seen_again():
    c = pd.read_csv(ROOT / "catalog.csv", dtype={"toi": str})
    blind = pd.read_csv(ROOT / "blindtest/schedule.csv", dtype={"toi": str})
    new = c[(c.action == "use_new_ephemeris") & (c.next_tess_sector <= 121)]
    assert set(new.toi) == set(blind.toi)
