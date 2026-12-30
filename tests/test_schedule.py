from pathlib import Path

import pandas as pd

from lost_transits import schedule

ROOT = Path(__file__).parents[1]


def test_stars_without_a_future_sector_stay_empty(tmp_path, monkeypatch):
    f, m = tmp_path / "s.csv", tmp_path / "m.csv"
    f.write_text("tid,tess_sectors\n7,116 133\n")
    m.write_text("sector,month\n116,2027-04\n133,2028-08\n")
    monkeypatch.setattr(schedule, "FILE", f)
    monkeypatch.setattr(schedule, "MONTHS", m)
    c = schedule.add(pd.DataFrame({"tid": [7, 8], "last_sector": [109, float("nan")]}))
    assert c.next_tess_sector[0] == 116 and c.next_tess_month[0] == "2027-04"
    assert c.next_tess_sector.isna()[1] and pd.isna(c.next_tess_month[1])


    # used already, or long gone without data: the next one counts
    for last in ([116, 116], [100, 125]):
        c = schedule.add(pd.DataFrame({"tid": [7, 8], "last_sector": last}))
        assert c.next_tess_sector[0] == 133 and c.next_tess_month[0] == "2028-08"


def test_schedule_and_blind_test_agree_on_the_objects_to_be_seen_again():
    plan = pd.read_csv(ROOT / "data/tess_schedule.csv")
    seen = plan[plan.tess_sectors.map(lambda s: int(s.split()[0]) <= 121)].tid
    c = pd.read_csv(ROOT / "blindtest/predictions.csv", dtype={"toi": str})
    blind = pd.read_csv(ROOT / "blindtest/schedule.csv", dtype={"toi": str})
    assert set(c[c.tid.isin(seen)].toi) == set(blind.toi)
