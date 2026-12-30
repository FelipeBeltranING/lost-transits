"""Command line interface: each subcommand reproduces one stage."""

import argparse
import json
import os
from pathlib import Path

# One thread per process: parallelism is over objects. Must be set before numpy loads.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")


def cmd_fetch(a):
    from . import fetch
    if a.snapshot:
        return fetch.snapshot()
    for name in fetch.QUERIES:
        print(name, json.dumps(fetch.fetch(name)))
    print("exoclock", json.dumps(fetch.fetch_exoclock()))
    print("exofop", json.dumps(fetch.fetch_exofop()))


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


def cmd_download(a):
    from .download import by_rank
    by_rank(a.first, a.last, workers=a.workers)


def cmd_validate(a):
    from .validate import extended, validate
    d, s = extended(workers=a.workers) if a.extended else validate(a.workers)
    print(d.round(3).to_string())
    print(json.dumps(s, indent=2))


def cmd_fit(a):
    from .batch import fit_ranks
    fit_ranks(a.first, a.last, a.workers, a.redo, a.out, retry=a.retry, max_steps=a.max_steps)


def cmd_vet(a):
    from .vet import vet_all
    print(len(vet_all(workers=a.workers, redo=a.redo)), "results checked")


def cmd_null(a):
    from .batch import null_test
    print(json.dumps(null_test(a.first, a.last, a.workers), indent=2))


def cmd_calibrate(a):
    from .calibrate import calibrate
    print(json.dumps(calibrate(a.first, a.last, a.trials, a.workers, a.start, a.out)[1], indent=2))


def cmd_catalog(a):
    from .batch import catalog
    print(json.dumps(catalog()[1], indent=2))


def cmd_figures(a):
    from .figures import make_all
    make_all()


def cmd_report(a):
    from .report import build
    build()


def cmd_viewer_data(a):
    from .viewer import build
    print(build(a.workers), "objects written to viewer/data")


def cmd_view(a):
    from .viewer import serve
    serve(a.port, not a.no_browser)


def cmd_schedule(a):
    from .schedule import build
    print(len(build()), "stars in future TESS sectors")


def cmd_update(a):
    from .update import run
    d = run(a.workers, a.max_stars, a.check)
    print("nothing to update" if d is None else f"{len(d)} objects updated; see updates/latest.md")


def cmd_blind_test(a):
    from . import blindtest
    if a.freeze:
        return print(len(blindtest.freeze()), "predictions written")
    _, s = blindtest.rehearse(workers=a.workers) if a.rehearse else blindtest.test(a.workers)
    print(json.dumps(s, indent=2))


def build_parser():
    p = argparse.ArgumentParser(prog="lost-transits", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("fetch", help="download the TOI and published-planet tables")
    q.add_argument("--snapshot", action="store_true",
                   help="unpack the dated tables stored in the repository instead")
    q.set_defaults(func=cmd_fetch)
    sub.add_parser("rank", help="propagate to 2030, classify and rank").set_defaults(func=cmd_rank)
    d = sub.add_parser("download", help="download all sectors for a range of ranks")
    d.set_defaults(func=cmd_download)
    f = sub.add_parser("fit", help="recover and refit a range of ranks (resumes by default)")
    f.add_argument("--redo", action="store_true", help="refit objects that already have a result")
    f.add_argument("--out", default="results/fits")
    f.add_argument("--retry", nargs="*", default=[], metavar="STATUS",
                   help="also refit objects with these statuses, e.g. not_converged")
    f.add_argument("--max-steps", type=int, default=12000)
    f.set_defaults(func=cmd_fit)
    n = sub.add_parser("null-test", help="false-alarm rate of the search")
    n.set_defaults(func=cmd_null)
    c = sub.add_parser("calibrate", help="inject known transits and test the timing errors")
    c.add_argument("--trials", type=int, default=1)
    c.add_argument("--start", type=int, default=0, help="index of the first trial (seed)")
    c.add_argument("--out", default="results/injections")
    c.set_defaults(func=cmd_calibrate)
    for q in (d, f, n, c):
        q.add_argument("first", type=int)
        q.add_argument("last", type=int)
    w = sub.add_parser("vet", help="look for missing transits and odd-even depth differences")
    w.add_argument("--redo", action="store_true")
    w.set_defaults(func=cmd_vet)
    sub.add_parser("schedule", help="when TESS looks at each object again (needs tess-point)"
                   ).set_defaults(func=cmd_schedule)
    sub.add_parser("catalog", help="write catalog.csv").set_defaults(func=cmd_catalog)
    sub.add_parser("figures", help="draw every figure").set_defaults(func=cmd_figures)
    sub.add_parser("report", help="fill the report with the current numbers"
                   ).set_defaults(func=cmd_report)
    v = sub.add_parser("validate", help="refit ten planets with precise reference ephemerides")
    v.add_argument("--extended", action="store_true", help="further Kepler planets instead")
    v.set_defaults(func=cmd_validate)
    x = sub.add_parser("viewer-data", help="write the curves of the web viewer (needs the light "
                       "curves)")
    x.set_defaults(func=cmd_viewer_data)
    y = sub.add_parser("view", help="open the web viewer on this computer")
    y.add_argument("--port", type=int, default=8000)
    y.add_argument("--no-browser", action="store_true")
    y.set_defaults(func=cmd_view)
    u = sub.add_parser("update", help="refit the objects with new TESS sectors and rebuild")
    u.add_argument("--check", action="store_true", help="only say how many stars have new sectors")
    u.add_argument("--max-stars", type=int, help="leave the rest for the next run")
    u.set_defaults(func=cmd_update)
    b = sub.add_parser("blind-test", help="compare the published ephemerides with new sectors")
    b.add_argument("--freeze", action="store_true", help="write the table of predictions")
    b.add_argument("--rehearse", action="store_true", help="run the test on held-out old sectors")
    b.set_defaults(func=cmd_blind_test)
    for q in (d, f, n, c, v, w, x, b, u):
        q.add_argument("--workers", type=int, default=8)
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    main()
