"""Offline arithmetic reader for isometric sublattices of prime index (ranks 2-5).

Usage (from any directory, Python 3.10+ static / 3.11.9 tested; assertions required, never -O or -OO):
    python -I -B reader.py --example
    python -I -B reader.py --quick [--workers N] [--json-out OUT.json]
    python -I -B reader.py --full  [--workers N] [--json-out OUT.json]
    python -I -B reader.py --rebuild [--ranks 2 3 4 5] [--workers N] [--certs DIR] [--refs DIR] [--types FILTER]
    python -I -B reader.py --damage [--json-out OUT.json]
    python -I -B reader.py --verify-sample PATH
    python -I -B reader.py --verify-cert PATH
    python -I -B reader.py --level4 [ARGS ...]   (dispatches to level4.main; see: python -I -B reader.py --level4 --help)

Process count convention: --workers N specifies EXTRA worker processes beside the driver process
(total processes = N + 1 when N > 1, or 1 when N == 1).
All output files (--json-out) must lie outside this package directory.
Exit codes: 0 pass (or cleanly unrun optional --level4 query), 1 check failure, 2 bad/missing input or integrity failure.
"""
import argparse
import json
import sys
import time
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")

# Under `python -I`, the script's directory is excluded from sys.path; insert the tree root once
# so `arith_core`, `tests`, and optional `level4` resolve when invoked from any working directory.
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
DATA = HERE / "data"


def _check_outside_pkg(path_str, label):
    p = Path(path_str).resolve()
    if p == HERE or HERE in p.parents:
        print(f"ERROR: {label} must lie outside the package directory ({HERE})", file=sys.stderr)
        raise SystemExit(2)
    return p


def _write_json_out(path_str, payload):
    p = _check_outside_pkg(path_str, "--json-out")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")


def _stage(name, kind, claims, fn):
    t0 = time.time()
    try:
        detail = fn()
        dt = round(time.time() - t0, 3)
        print(f"PASS {name} [{kind}] ({dt:.2f}s)", flush=True)
        return {"stage": name, "kind": kind, "claims": claims, "passed": True, "seconds": dt, "detail": detail}
    except Exception as exc:
        dt = round(time.time() - t0, 3)
        print(f"FAIL {name} [{kind}] ({dt:.2f}s): {type(exc).__name__}: {exc}", flush=True)
        return {
            "stage": name,
            "kind": kind,
            "claims": claims,
            "passed": False,
            "seconds": dt,
            "error": f"{type(exc).__name__}: {exc}",
        }


def _check_samples():
    from arith_core import sample_check

    samples = sorted((DATA / "samples").glob("*.json"))
    assert len(samples) == 21, f"expected 21 samples, found {len(samples)}"
    n_neg = sum(bool(json.loads(f.read_bytes()).get("expect_fail")) for f in samples)
    assert n_neg == 6, f"expected 6 negative samples, found {n_neg}"
    res = sample_check.check_files(samples, verbose=False)
    assert res["failed"] == 0, res["details"]
    return {
        "samples_total": res["total"],
        "samples_positive": res["total"] - n_neg,
        "samples_negative_controls_rejected": n_neg,
    }


def _run_suite(full, workers):
    from arith_core import cert_check, examples, join400_check, level2_checks, prime_checks, rebuild_driver, traps

    t_all = time.time()
    ranks = [2, 3, 4, 5] if full else [2, 3]
    stages = [
        _stage(
            "samples",
            "LIVE_EXACT",
            "thm:primes; thm:primemin(1)-(4); thm:min(1),(2); thm:five(1),(3),(5); tab:three",
            _check_samples,
        ),
        _stage(
            "cert_check_standalone",
            "ARCHIVE_WITNESS_VERIFIED",
            "thm:kernel; thm:hier(1),(2)",
            lambda: (lambda r: (r if r["all_as_expected"] else (_ for _ in ()).throw(AssertionError(r["unexpected"]))))(
                cert_check.check_files(sorted((DATA / "certs").glob("CERTS_rank*.json")))
            ),
        ),
        _stage(
            "examples",
            "LIVE_AND_WITNESS",
            "thm:primes; thm:primemin(1),(4); thm:kernel; thm:five(1),(3)",
            lambda: examples.run(DATA, print_text=False),
        ),
        _stage(
            "prime_flag_five_minima",
            "REGENERATED_AND_WITNESS",
            "thm:primes; thm:primemin(1)-(4); thm:five(3)",
            lambda: prime_checks.run_all_witnesses(DATA / "witnesses"),
        ),
        _stage(
            "join400",
            "LIVE_EXACT",
            "thm:primemin(4); thm:five(3)",
            join400_check.run,
        ),
        _stage(
            "level2_minima",
            "REGENERATED_CENSUS",
            "thm:min(1),(2)",
            lambda: level2_checks.run_all(DATA / "witnesses"),
        ),
        _stage(
            "traps",
            "REGENERATED_EXACT",
            "lem:cover(1),(3); thm:kernel",
            traps.run_all,
        ),
        _stage(
            "common_group_quotes",
            "REGENERATED_GENERATOR",
            "thm:kernel; thm:five(2)",
            lambda: rebuild_driver.run_quotes(workers=workers),
        ),
        _stage(
            "rebuild_ranks_" + "_".join(map(str, ranks)),
            "REGENERATED_AND_CERT_BOUND",
            "thm:kernel; thm:hier(1),(2); thm:five(2); lem:cover",
            lambda: rebuild_driver.run_rebuild(
                workers=workers,
                ranks=ranks,
                certdir=DATA / "certs",
                refdir=DATA / "reference",
                filt="",
                verbose=False,
            ),
        ),
    ]
    all_ok = all(s["passed"] for s in stages)
    verdict = ("PASS full" if full else "PASS quick") if all_ok else ("FAIL full" if full else "FAIL quick")
    summary = {
        "mode": "full" if full else "quick",
        "verdict": verdict,
        "python": sys.version,
        "workers_extra": workers,
        "total_processes_max": workers + 1 if workers > 1 else 1,
        "total_seconds": round(time.time() - t_all, 3),
        "level4_status": "not run by core suite; run `python -I -B reader.py --level4` separately",
        "equivalence_notes": {
            "ranks_2_to_4_certs": "presentations in maximal-order hull Lambda, bound 1-to-1 by Hermite key",
            "rank_4_pure_eisenstein": "30 presentations of (x^2 +- 2x + 4)^2 with common cycle and K = K' (unordered pair trivial)",
            "rank_5_exceptional": "1,212 presentations in 6 exceptional types (120 exchange, 300 fixed-line cycle, 396 neither with K = K', 396 with K != K' and no conjugator in U)",
            "det_400_residuals": "64 residual tuples at det 400 forming 1 marked isometry orbit (unordered member pair)",
        },
        "stages": stages,
    }
    print(
        json.dumps(
            {
                "verdict": verdict,
                "total_seconds": summary["total_seconds"],
                "level4_status": "unrun",
            }
        ),
        flush=True,
    )
    return summary, 0 if all_ok else 1


def _dispatch_level4(l4_argv):
    try:
        import level4
    except ModuleNotFoundError:
        if "--help" in l4_argv or "-h" in l4_argv:
            print("Level 4 companion package (level4/) is not installed in this standalone arithmetic reader tree.")
            print("When assembled with level4/, this command dispatches directly to level4.main(ARGS).")
            return 0
        payload = {
            "route": "level4",
            "status": "unrun",
            "reason": "level4 package is absent from this standalone arithmetic reader tree",
            "missing_slots": ["level4"],
        }
        print(json.dumps(payload, indent=2, sort_keys=True))
        if "--json-out" in l4_argv:
            idx = l4_argv.index("--json-out")
            if idx + 1 < len(l4_argv):
                _write_json_out(l4_argv[idx + 1], payload)
        return 2 if "--require-external" in l4_argv else 0
    return int(level4.main(l4_argv) or 0)


def main(argv=None):
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    # Pure passthrough dispatch to level4.main(argv) when --level4 is requested
    if raw_argv and raw_argv[0] == "--level4":
        return _dispatch_level4(raw_argv[1:])

    ap = argparse.ArgumentParser(
        description="Offline arithmetic reader (standard library only, assertions required).",
        epilog="Level 4 companion dispatch: python -I -B reader.py --level4 [ARGS ...] "
               "(see: python -I -B reader.py --level4 --help)",
    )
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--example", action="store_true", help="Run literal-coordinate worked examples.")
    mode.add_argument("--quick", action="store_true", help="Run all checks except ranks 4-5 of the rebuild.")
    mode.add_argument("--full", action="store_true", help="Run all checks including the full rank 2-5 rebuild.")
    mode.add_argument("--rebuild", action="store_true", help="Run only the module-coverage and certificate-binding rebuild.")
    mode.add_argument("--damage", action="store_true", help="Run adverse/mutation tests on temporary copies.")
    mode.add_argument("--verify-sample", metavar="PATH", help="Check one literal pair or mod-k sample JSON.")
    mode.add_argument("--verify-cert", metavar="PATH", help="Check one Weil-type certificate JSON.")
    mode.add_argument("--level4", action="store_true", help="Dispatch all following arguments to level4.main(args).")

    ap.add_argument("--workers", type=int, default=2, help="Extra worker processes beside the driver (default 2).")
    ap.add_argument("--ranks", type=int, nargs="+", default=[2, 3, 4, 5], help="Ranks for --rebuild (default: 2 3 4 5).")
    ap.add_argument("--certs", default=str(DATA / "certs"), help="Certificate directory for --rebuild.")
    ap.add_argument("--refs", default=str(DATA / "reference"), help="Reference directory for --rebuild.")
    ap.add_argument("--types", default="", help="Optional '|'-separated exact type filter for --rebuild.")
    ap.add_argument("--json-out", help="Write structured JSON receipt outside the package directory.")

    args = ap.parse_args(raw_argv)
    if args.workers < 1:
        print("ERROR: --workers must be >= 1", file=sys.stderr)
        return 2
    if args.json_out:
        _check_outside_pkg(args.json_out, "--json-out")

    if args.example:
        from arith_core import examples

        out = examples.run(DATA, print_text=True)
        if args.json_out:
            _write_json_out(args.json_out, out)
        return 0

    if args.quick or args.full:
        summary, code = _run_suite(full=args.full, workers=args.workers)
        if args.json_out:
            _write_json_out(args.json_out, summary)
        return code

    if args.rebuild:
        from arith_core import rebuild_driver

        try:
            res = rebuild_driver.run_rebuild(
                workers=args.workers,
                ranks=args.ranks,
                certdir=Path(args.certs),
                refdir=Path(args.refs),
                filt=args.types,
                verbose=True,
            )
            payload = {"verdict": "PASS rebuild", "ranks": args.ranks, "summary": res}
            if args.json_out:
                _write_json_out(args.json_out, payload)
            return 0
        except Exception as exc:
            print(f"FAIL rebuild: {type(exc).__name__}: {exc}", file=sys.stderr)
            if args.json_out:
                _write_json_out(args.json_out, {"verdict": "FAIL rebuild", "error": f"{type(exc).__name__}: {exc}"})
            return 1

    if args.damage:
        from tests import damage

        summary, code = damage.run_all(HERE)
        if args.json_out:
            _write_json_out(args.json_out, summary)
        return code

    if args.verify_sample:
        from arith_core import sample_check

        p = Path(args.verify_sample)
        if not p.is_file():
            print(f"ERROR: sample file not found: {p}", file=sys.stderr)
            return 2
        res = sample_check.check_files([p], verbose=True)
        if args.json_out:
            _write_json_out(args.json_out, res)
        return 0 if res["failed"] == 0 else 1

    if args.verify_cert:
        from arith_core import cert_check

        p = Path(args.verify_cert)
        if not p.is_file():
            print(f"ERROR: certificate file not found: {p}", file=sys.stderr)
            return 2
        res = cert_check.check_files([p], verbose=True)
        print(json.dumps(res))
        if args.json_out:
            _write_json_out(args.json_out, res)
        return 0 if res["all_as_expected"] else 1

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
