import pandas as pd
import pytest

from lost_transits import notes


@pytest.mark.parametrize(("comment", "caution"), [
    ("large; possible EB", "possible_binary"),
    ("TFOP APC; retired as SB2", "possible_binary"),
    ("TFOP APC/BEB", "possible_binary"),
    ("two consecutive transits; possible TTVs", "possible_ttv"),
    ("period could be half (7.2 d); possible eccentric EB", "possible_binary;period_unsure"),
    ("found in faint search; retired as TFOP FP/NEB due to offset", "false_positive"),
    ("match to NEB/FP TOI 844; SG1 confirms this is the correct source", ""),
    ("alerted on TOI-4279 but retired as TFOP FP/NPC; SG1 finds this target is the source", ""),
    ("WASP-24 b; NEB contaminating light curve", ""),
    ("ambiguous period; many transits; period validated as 13.04 days", ""),
    ("found in faint-star QLP search", ""),
    (float("nan"), ""),
])
def test_cautions(comment, caution):
    assert notes.cautions(comment) == caution


def test_comments_are_joined_by_toi_number(tmp_path):
    f = tmp_path / "exofop.csv"
    pd.DataFrame({"TIC ID": [1, 1], "TOI": ["10.10", "10.01"], "Comments": [" possible EB ", None]}
                 ).to_csv(f, index=False)
    assert notes.load(f) == {"10.10": "possible EB"}
