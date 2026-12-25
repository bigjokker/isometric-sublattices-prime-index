"""MATH replays of the two published inputs (each runs code from the supplied archive, never from this tree).

  index_two      the IndexTwo edition's own tests and verifier (needs its pinned packages; reported unrun without them),
                 compared field by field with the edition's reference_run.json
  lt_integrity   lattice-theta 1.2.0's own checksum verifier
  lt_det280      lattice-theta's certificate check of the determinant-280 example
  join280        own code: the published det-280 parent and label are the Conway-Sloane template (1,4,7,10) with
                 1111/1111 (all parent isometries enumerated, label transported)
  lt_census      lattice-theta's census replay ('code/rank4_gap_census.py replay'), compared chunk by chunk with the
                 published replays in reports/rank4-gap-census/ (timing fields 'seconds' and path labels 'file' ignored)

lattice-theta's scripts import sibling modules, so they run as that release documents, with -E -s -B (environment
and user site ignored, no bytecode); IndexTwo's run with -I -B.  Child processes are windowless.
"""
import hashlib
import importlib.metadata as md
import json
import os
import subprocess
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

from . import families as F
from .exact import isometries_between, label_image, mat

PY_IT = [sys.executable, "-I", "-B"]
PY_LT = [sys.executable, "-E", "-s", "-B"]
CENSUS_280 = ["odd-div4-280", "even-div4-280"]
CENSUS_CLOSURE = ["odd-notdiv4-169-279", "odd-div4-25-279", "even-odd-202-279", "even-div4-65-279"]
NOWIN = {"creationflags": subprocess.CREATE_NO_WINDOW} if os.name == "nt" else {}


def run(cmd, cwd, log):
    t0 = time.time()
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}
    cp = subprocess.run(cmd, cwd=str(cwd), capture_output=True, env=env, stdin=subprocess.DEVNULL, **NOWIN)
    out = cp.stdout.replace(b"\r\n", b"\n")
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_bytes(out)
    log.with_suffix(".stderr.txt").write_bytes(cp.stderr.replace(b"\r\n", b"\n"))
    tail = out.decode("utf-8", "replace").strip().splitlines()[-3:]
    return cp.returncode, round(time.time() - t0, 1), hashlib.sha256(out).hexdigest(), tail


def shown(cmd, cwd_label):
    """command as printed in receipts: interpreter as 'python', paths relative to the extraction root"""
    return " ".join(["python"] + [str(c) for c in cmd[1:]]) + "   (in %s)" % cwd_label


def step(name, kind, claims, passed, **kw):
    return dict(step=name, kind=kind, claims=claims, passed=passed, **kw)


def index_two(edition, out, workers, pins):
    want = pins["index_two"]["replay_packages"]
    have = {}
    for p in want:
        try:
            have[p] = md.version(p)
        except Exception:
            have[p] = None
    if have != want:
        return [step("index_two", "MATH", ["thm:hier(3)", "thm:min(4)", "cor:det"], None, status="unrun",
                     reason="the IndexTwo verifier needs its pinned packages %s; installed %s; nothing was installed"
                            % (want, have))]
    res = []
    code, dt, h, tail = run(PY_IT + ["test_certificates.py"], edition, out / "logs" / "index_two_tests.txt")
    res.append(step("index_two_tests", "MATH", ["thm:hier(3)"], code == 0, exit=code, seconds=dt, stdout_sha256=h,
                    tail=tail, command=shown(PY_IT + ["test_certificates.py"], "edition/")))
    rep = out / "index_two" / "replay.json"
    rep.parent.mkdir(parents=True, exist_ok=True)
    cmd = PY_IT + ["verify.py", "--workers", str(workers), "--report", str(rep)]
    code, dt, h, tail = run(cmd, edition, out / "logs" / "index_two_verify.txt")
    diffs, summary = ["no report"], {}
    if code == 0 and rep.is_file():
        diffs, summary = compare_index_two(json.loads(rep.read_text(encoding="utf-8")),
                                           json.loads((edition / "reference_run.json").read_text(encoding="utf-8")))
    res.append(step("index_two_verify", "MATH", ["thm:hier(3)", "thm:min(4)", "cor:det"], code == 0 and not diffs,
                    exit=code, seconds=dt, stdout_sha256=h, tail=tail, differences_from_reference_run=diffs,
                    summary=summary, command=shown(PY_IT + ["verify.py", "--workers", str(workers), "--report",
                                                            "OUT/index_two/replay.json"], "edition/")))
    return res


def compare_index_two(r, ref):
    diffs = []
    if r.get("verdict_coverage") != ref["verdict_coverage"]:
        diffs.append("verdict_coverage")
    for k in ref["cover"]:
        if r.get("cover", {}).get(k) != ref["cover"][k]:
            diffs.append("cover." + k)
    for k, v in ref["proper"].items():
        if r.get("totals", {}).get(k, 0) != v:
            diffs.append("proper." + k)
    if r.get("cases") != ref["cover"]["tree_roots"]:
        diffs.append("cases")
    for part in ("strict_a4", "strict_d4"):
        if len(r.get(part, [])) != len(ref[part]):
            diffs.append(part + ".length")
        for x, y in zip(r.get(part, []), ref[part]):
            for k, v in y.items():
                if x.get(k) != v:
                    diffs.append("%s.%s" % (part, k))
    total = r.get("totals", {}).get("nodes", 0) + sum(x["nodes"] for x in r.get("strict_a4", [])) + \
        sum(x["nodes"] for x in r.get("strict_d4", []))
    if total != ref["total_tree_node_occurrences"]:
        diffs.append("total_tree_node_occurrences")
    if r.get("family_identities") != ref["family_identities"] or r.get("characteristics") != ref["characteristics"]:
        diffs.append("family_identities/characteristics")
    summary = {"verdict_coverage": r.get("verdict_coverage"), "cases": r.get("cases"),
               "tree_node_occurrences": total, "CS_leaves": r.get("totals", {}).get("CS_leaves"),
               "105_leaves": r.get("totals", {}).get("105_leaves"),
               "isometry_leaves": r.get("totals", {}).get("isometry_leaves")}
    return diffs, summary


def lt_integrity(lt, out):
    cmd = PY_LT + ["scripts/verify_integrity.py"]
    code, dt, h, tail = run(cmd, lt, out / "logs" / "lt_integrity.txt")
    return step("lt_integrity", "HASH", ["thm:min(3)"], code == 0, exit=code, seconds=dt, stdout_sha256=h, tail=tail,
                command=shown(cmd, "lattice-theta release root"))


def lt_det280(lt, out):
    d280 = out / "lattice_theta" / "det280.json"
    d280.parent.mkdir(parents=True, exist_ok=True)
    cmd = PY_LT + ["code/verify_rank4_det280.py", "--output", str(d280)]
    code, dt, h, tail = run(cmd, lt, out / "logs" / "lt_det280.txt")
    r = json.loads(d280.read_text(encoding="utf-8")) if d280.is_file() else {}
    ok = code == 0 and r.get("verdict") == "verified_level_4" and r.get("determinant") == 280
    return step("lt_det280", "MATH", ["thm:min(3)"], ok, exit=code, seconds=dt, stdout_sha256=h, tail=tail,
                verdict=r.get("verdict"), command=shown(PY_LT + ["code/verify_rank4_det280.py", "--output",
                                                                 "OUT/lattice_theta/det280.json"],
                                                        "lattice-theta release root")), r


def join280(r):
    """own code: all isometries from the published det-280 parent onto the Conway-Sloane parent H(1,4,7,10), and the
    image of the published label under each"""
    if not r:
        return step("join280", "MATH", ["thm:min(3)"], False, note="no det-280 certificate output")
    G, a, b = mat(r["G"]), r["a"], r["b"]
    Gcs = F.HCS([1, 4, 7, 10])
    maps = isometries_between(G, Gcs)                   # x_cs = X x_published
    carry = [label_image(X, a, b) == (F.ACS, F.BCS) for X in maps]
    ok = bool(maps) and all(carry)
    return step("join280", "MATH", ["thm:min(3)"], ok, published_parent=r["G"], published_label=[a, b],
                parent_isometries=len(maps), carrying_label_to_1111_1111=sum(carry),
                statement="the published det-280 example is the Conway-Sloane template (1,4,7,10) with its label")


def census_command(regions, workers, cdir):
    return PY_LT + ["code/rank4_gap_census.py", "replay", "--regions"] + list(regions) + \
        ["--workers", str(workers), "--out", str(cdir)]


def compare_census(regions, cdir, lt):
    """the comparison of the census step: each region's fresh replay must be all_verified and equal, chunk by chunk and
    in its totals, to the published replay, with the timing field 'seconds' and the path label 'file' removed"""
    bad, info = [], {}
    strip = lambda rows: [{k: v for k, v in x.items() if k not in ("seconds", "file")} for x in rows]
    for reg in regions:
        fresh_p = Path(cdir) / (reg + "-replay.json")
        if not fresh_p.is_file():
            bad.append(reg)
            info[reg] = {"missing": True}
            continue
        fresh = json.loads(fresh_p.read_text(encoding="utf-8"))
        pub = json.loads((Path(lt) / "reports" / "rank4-gap-census" / (reg + "-replay.json")).read_text(encoding="utf-8"))
        summ = json.loads((Path(lt) / "reports" / "rank4-gap-census" / (reg + "-summary.json")).read_text(encoding="utf-8"))
        same = strip(fresh["chunks"]) == strip(pub["chunks"]) and fresh["totals"] == pub["totals"]
        if not (fresh.get("all_verified") and same):
            bad.append(reg)
        info[reg] = {"all_verified": fresh.get("all_verified"), "equal_to_published_replay": same,
                     "chunks": fresh.get("chunks_done"), "classes": fresh["totals"].get("classes"),
                     "published_summary_zeros_without_witness": summ["totals"].get("zeros_without_witness"),
                     "published_summary_zero_levels": summ["totals"].get("zero_levels")}
    return bad, info


def lt_census(lt, out, workers, full):
    regions = CENSUS_280 + (CENSUS_CLOSURE if full else [])
    cdir = out / "lattice_theta" / "census"
    cmd = census_command(regions, workers, cdir)
    code, dt, h, tail = run(cmd, lt, out / "logs" / "lt_census.txt")
    bad, info = compare_census(regions, cdir, lt) if code == 0 else (regions, {})
    return step("lt_census", "MATH", ["thm:min(3)"], code == 0 and not bad, exit=code, seconds=dt, stdout_sha256=h,
                tail=tail, regions=regions, census=info, regions_failing=bad,
                scope="det 280 and the four closure regions 25..279 of Theorem D" if full else
                      "det 280 only; the closure regions 25..279 need --full-census",
                command=shown(census_command(regions, workers, "OUT/lattice_theta/census"),
                              "lattice-theta release root"))
