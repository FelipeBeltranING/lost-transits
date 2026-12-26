"""Comments that the TESS team left on ExoFOP, and the cautions they contain.

The comment is copied as it is. The cautions are found with the expressions below, which only
cover wording that puts the planet or its predicted times in doubt. They never change `action`.
"""

import re

import pandas as pd

CAUTIONS = {
    # EB, BEB, SB1, SB2: eclipsing, background eclipsing or spectroscopic binary
    "possible_binary": r"\bB?EB\b|\bEBLM\b|\bSB[12]?\b|eclips|ellipsoidal",
    "false_positive": r"(?:;|this one) retired as TFOP FP",  # not "match to FP TOI ..."
    "possible_ttv": r"\bTTVs?\b",
    "period_unsure": r"period (?:is probably|could be|may be|might be|not well)|ambiguous period",
}
SETTLED = {"period_unsure": r"period validated"}


def cautions(comment):
    if not isinstance(comment, str):
        return ""
    return ";".join(k for k, x in CAUTIONS.items() if re.search(x, comment, re.I)
                    and not (k in SETTLED and re.search(SETTLED[k], comment, re.I)))


def load(path="data/raw/exofop.csv"):
    """toi -> comment, for the TOIs that have one."""
    t = pd.read_csv(path, dtype={"TOI": str}, usecols=["TOI", "Comments"]).dropna()
    return dict(zip(t.TOI, t.Comments.str.strip(), strict=True))
