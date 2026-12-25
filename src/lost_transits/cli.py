"""Command line interface: each subcommand reproduces one stage."""

import argparse
import json
from pathlib import Path


def cmd_fetch(a):
    from . import fetch
    for name in fetch.QUERIES:
        print(name, json.dumps(fetch.fetch(name)))


def cmd_rank(a):
    from . import literature, propagate, rank
    t = propagate.propagate(propagate.load_toi("data/raw/toi.csv"))
    out = Path("results")
    out.mkdir(exist_ok=True)
    ranked, unranked = rank.rank(t)
    ranked = literature.crossmatch(ranked, "data/raw/ps.csv")
    sens = rank.sensitivity(ranked)
    ranked["top100_frequency"] = sens.pop("top_frequency")
    s = propagate.summary(t)
    s["ranked"], s["unranked"] = len(ranked), len(unranked)
    s["unranked_reasons"] = unranked.unranked_reason.value_counts().to_dict()
    s["literature"] = literature.summary(ranked)
    s["sensitivity"] = sens
    cols = ["toi", "tid", "tfopwg_disp", "group", "unusable", "suspect", "lost",
            "phase_unconstrained", "loss_ratio", "sigma_t_days", "n_orbits", "pl_orbper", "sig_p",
            "pl_tranmid", "sig_t0", "pl_trandurh", "pl_trandep", "pl_rade", "st_tmag", "rowupdate"]
    t[cols].to_csv(out / "propagated.csv", index=False)
    ranked.to_csv(out / "ranking.csv", index=False)
    unranked[cols + ["unranked_reason"]].to_csv(out / "unranked.csv", index=False)
    t.loc[t.group != "clean", cols].to_csv(out / "excluded.csv", index=False)
    (out / "summary.json").write_text(json.dumps(s, indent=2) + "\n")
    print(json.dumps(s, indent=2))


def build_parser():
    p = argparse.ArgumentParser(prog="lost-transits", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fetch", help="download the TOI and published-planet tables"
                   ).set_defaults(func=cmd_fetch)
    sub.add_parser("rank", help="propagate to 2030, classify and rank").set_defaults(func=cmd_rank)
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    main()
