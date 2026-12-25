"""Command line of the Level 4 checks:  python -I -B reader.py --level4 [options]

  (no option)            marked-family checks, standard library, about a minute on one core
  --index-two PATH       the published IndexTwo file (rank4-index-two-2026-11-30.zip, DOI 10.5281/zenodo.24702442)
  --lattice-theta PATH   lattice-theta 1.2.0 (the deposited file or any container with the same 566-file content,
                         DOI 10.5281/zenodo.23547917)
  --full-census          add the four closure regions 25..279 of Theorem D to the census replay (about 60 CPU-minutes)
  --workers N            worker processes beside the driver for the two published verifiers (default 1)
  --out DIR              new or empty folder outside this tree; required with an input or with --damage inputs
  --json-out PATH        the receipt (outside this tree); also written to DIR/LEVEL4_RECEIPT.json when --out is given
  --require-external     fail (exit 2) unless both published routes run and pass
  --damage               failure tests: every marked check on damaged data, and damaged or mislabelled inputs

Exit codes: 0 every step that ran passed (a route without its input is reported "unrun"); 1 a mathematical check
failed; 2 a missing, damaged or mislabelled input, a refused option, or an integrity failure.
Identification (HASH) and mathematics (MATH) are separate steps; a HASH step proves no mathematics.
"""
import argparse
import json
import os
import platform
import sys
import time
from pathlib import Path

from . import damage, enumeration, external, inputs, marked

TREE = Path(__file__).resolve().parents[1]
CLAIM_ROUTES = {
    "thm:hier(3)": "Level 4 = Conway-Sloane with four distinct weights, or 105 with reduced slope off -1,1,3,5,7: own "
                   "marked checks; plus IndexTwo Theorem 1.1 (replayed by its verifier), IndexTwo Theorem 3.2 and "
                   "Cervino-Hein (cited)",
    "thm:min(3)": "280: route A = lattice-theta 1.2.0 Theorem D (integrity, det-280 certificate, join, census replay); "
                  "route B = thm:kernel, thm:hier(1), thm:min(1) (core arithmetic, reader.py --quick) with thm:hier(3), "
                  "the weights and the eleven points",
    "thm:min(4)": "784 and 1600: eleven points, transport, 1600 minima, Aut counts; plus IndexTwo Theorem 1.1",
    "cor:det": "template arithmetic and controls; plus thm:kernel (core arithmetic) and IndexTwo Theorem 1.1",
}


def _outside(p):
    p = Path(p).resolve()
    return p != TREE and TREE not in p.parents


def _print(rec):
    kind = rec.get("kind", "MATH")
    if rec.get("status") == "unrun":
        print("UNRUN %s [%s] %s" % (rec.get("step", rec.get("id")), kind, rec.get("reason", "")), flush=True)
    else:
        print("%s %s [%s]" % ("PASS" if rec["passed"] else "FAIL", rec.get("step", rec.get("id")), kind), flush=True)


def main(argv=None):
    if not __debug__:
        print("refused: run Python with assertions enabled (no -O or -OO)")
        return 2
    ap = argparse.ArgumentParser(prog="reader.py --level4", description=__doc__.splitlines()[0])
    ap.add_argument("--index-two", dest="index_two")
    ap.add_argument("--lattice-theta", dest="lattice_theta")
    ap.add_argument("--full-census", action="store_true")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out")
    ap.add_argument("--json-out")
    ap.add_argument("--require-external", action="store_true")
    ap.add_argument("--damage", action="store_true")
    try:
        a = ap.parse_args(argv)
    except SystemExit as ex:                 # --help exits 0; a refused option exits 2
        return 0 if ex.code in (0, None) else 2
    if a.workers < 1:
        print("refused: --workers must be at least 1")
        return 2
    for p in (a.out, a.json_out):
        if p and not _outside(p):
            print("refused: output paths must lie outside the tree")
            return 2
    supplied = {k: v for k, v in (("index_two", a.index_two), ("lattice_theta", a.lattice_theta)) if v}
    out = None
    if a.out:
        out = Path(a.out).resolve()
        if out.exists() and any(out.iterdir()):
            print("refused: --out must be new or empty")
            return 2
        out.mkdir(parents=True, exist_ok=True)
    elif supplied:
        print("refused: --out DIR is required when a published input is supplied")
        return 2
    t0 = time.time()
    rec = {"tool": "level4", "python": sys.version.split()[0], "platform": platform.system(),
           "flags": "-I -B, assertions on", "options": {"full_census": a.full_census, "workers": a.workers,
                                                       "damage": a.damage, "require_external": a.require_external,
                                                       "supplied": sorted(supplied)},
           "steps": [], "claims": CLAIM_ROUTES}
    status = 0
    # 1. marked-family checks (always)
    for fn in marked.ALL + enumeration.ALL:
        r = fn()
        rec["steps"].append(r)
        _print(r)
        if not r["passed"]:
            status = max(status, 1)
    # 2. damage tests
    if a.damage:
        cases = damage.marked_cases()
        ok = all(c["behaved"] for c in cases)
        rec["steps"].append({"step": "damage_marked", "kind": "MATH", "passed": ok, "cases": cases,
                             "claims": ["thm:hier(3)", "thm:min(4)"]})
        _print(rec["steps"][-1])
        status = max(status, 0 if ok else 1)
    # 3. published inputs: identification first
    pins, man = inputs.load_pins()
    ident = {}
    if "index_two" in supplied:
        ident["index_two"] = inputs.identify_index_two(supplied["index_two"], pins)
    if "lattice_theta" in supplied:
        acc, why, det = inputs.identify_lattice_theta(supplied["lattice_theta"], pins, man)
        ident["lattice_theta"] = (acc, why)
    for slot, (acc, why) in ident.items():
        rec["steps"].append({"step": "identify_" + slot, "kind": "HASH", "passed": acc, "note": why,
                             "claims": ["identity of the published input; no mathematics"]})
        _print(rec["steps"][-1])
    if any(not acc for acc, _ in ident.values()):
        status = 2
    elif supplied:
        if a.damage:
            if len(supplied) == 2:
                cases = damage.input_cases(supplied["index_two"], supplied["lattice_theta"], out / "work" / "damage")
                ok = all(c["behaved"] for c in cases)
                rec["steps"].append({"step": "damage_inputs", "kind": "HASH", "passed": ok, "cases": cases,
                                     "claims": ["identification rejects damaged, missing and mislabelled inputs"]})
                _print(rec["steps"][-1])
                status = max(status, 0 if ok else 2)
            else:
                rec["steps"].append({"step": "damage_inputs", "kind": "HASH", "passed": None, "status": "unrun",
                                     "reason": "needs both published inputs"})
                _print(rec["steps"][-1])
        if "index_two" in supplied:
            root = inputs.extract(supplied["index_two"], out / "work" / "index_two")
            for r in external.index_two(root / "edition", out, a.workers, pins):
                rec["steps"].append(r)
                _print(r)
                if r["passed"] is False:
                    status = max(status, 1)
                elif r["passed"] is None and a.require_external:
                    status = max(status, 2)
        if "lattice_theta" in supplied:
            lt = inputs.extract(supplied["lattice_theta"], out / "work" / "lattice_theta")
            s1 = external.lt_integrity(lt, out)
            s2, d280 = external.lt_det280(lt, out)
            s3 = external.join280(d280)
            s4 = external.lt_census(lt, out, a.workers, a.full_census)
            for r in (s1, s2, s3, s4):
                rec["steps"].append(r)
                _print(r)
                if not r["passed"]:
                    status = max(status, 1)
    for slot in ("index_two", "lattice_theta"):
        if slot not in supplied:
            rec["steps"].append({"step": slot, "kind": "MATH", "passed": None, "status": "unrun",
                                 "reason": "no %s supplied (--%s PATH)" % (slot.replace("_", "-"),
                                                                           slot.replace("_", "-"))})
            _print(rec["steps"][-1])
            if a.require_external:
                status = 2
    rec["seconds"] = round(time.time() - t0, 1)
    rec["exit_code"] = status
    rec["verdict"] = {0: "PASS" + ("" if len(supplied) == 2 else " (published routes not supplied are unrun)"),
                      1: "FAIL (mathematical check)", 2: "FAIL (input, option or integrity)"}[status]
    text = json.dumps(rec, indent=1, default=str) + "\n"
    if out:
        (out / "LEVEL4_RECEIPT.json").write_text(text, encoding="utf-8", newline="\n")
    if a.json_out:
        Path(a.json_out).write_text(text, encoding="utf-8", newline="\n")
    print("LEVEL4 " + rec["verdict"], flush=True)
    return status
