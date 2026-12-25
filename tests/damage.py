"""Adverse and mutation tests for arithmetic-reader.

Every test runs on a fresh temporary copy outside the package directory; the shipping tree is never modified.
Covers:
  - assertions disabled (-O refusal) across reader.py, integrity.py, and arith_core
  - integrity checker rejections (omitted, duplicate, malformed, escaping, absolute, backslash, missing, altered, unlisted)
  - missing type / missing row / duplicated row / altered digest / altered ROWS count
  - missing, duplicated, misbound module, and misbound row certificates (including downstream-only!)
  - missing and duplicated literal samples, misbound expectations
  - sign and primitive-condition changes (odd label, zero label, non-primitive row mod k, trace-zero corner)
  - wrong marked transports (including downstream-only genuine G-isometry that fails mark exchange!)
  - dropped endpoints and dropped residual / duplicated residual / damaged Level 2 uniqueness
  - optional external route failure with missing paths
"""
import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")

PY = [sys.executable, "-I", "-B"]
PY_O = [sys.executable, "-I", "-B", "-O"]
ROW4 = "x^2+2x+4 * x^2+2x+4"
ROW4_ALT = "x^2-2x+4 * x^2-2x+4"
ROW5 = "x+2 * x^2+2x+4 * x^2+2x+4"


def _run(cmd, cwd, use_opt=False):
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}
    r = subprocess.run((PY_O if use_opt else PY) + cmd, cwd=str(cwd), env=env, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def _pos(certs, prefix):
    return [i for i, z in enumerate(certs) if z["expect"] == "PASS" and z["id"].startswith(prefix)]


def run_all(pkg_root):
    pkg = Path(pkg_root).resolve()
    data = pkg / "data"
    results = []

    def record(name, branch, kind, ok, detail):
        results.append({"case": name, "branch": branch, "kind": kind, "passed": bool(ok), "detail": detail})
        print(f"{'PASS' if ok else 'FAIL'} {name} [{branch}] {detail}", flush=True)

    def expect_nonzero(name, branch, kind, cmd, cwd, needles, use_opt=False):
        code, out = _run(cmd, cwd, use_opt=use_opt)
        if isinstance(needles, str):
            needles = (needles,)
        hit = next((n for n in needles if n in out), None)
        ok = code != 0 and hit is not None
        record(name, branch, kind, ok, f"exit={code} matched={hit!r}" if ok else f"exit={code} out={out[-300:]!r}")

    with tempfile.TemporaryDirectory(prefix="arith_damage_") as td_str:
        td = Path(td_str)

        # 1. Assertions disabled (-O) refusal
        expect_nonzero("opt_refused:reader", "assertions", "runtime_guard", [str(pkg / "reader.py"), "--example"], pkg, "Assertions are required", use_opt=True)
        expect_nonzero("opt_refused:integrity", "assertions", "runtime_guard", [str(pkg / "integrity.py")], pkg, "Assertions are required", use_opt=True)
        expect_nonzero("opt_refused:arith_core", "assertions", "runtime_guard",
                       ["-c", f"import sys; sys.path.insert(0, {str(pkg)!r}); import arith_core"],
                       pkg, "Assertions are required", use_opt=True)

        # 2. Integrity checker damage tests on a temp copy
        def make_pkg_copy(tag):
            dest = td / ("pkg_" + tag)
            shutil.copytree(pkg, dest, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
            return dest

        pk = make_pkg_copy("omitted")
        sfile = pk / "SHA256SUMS"
        lines = sfile.read_text(encoding="utf-8").splitlines()
        sfile.write_text("\n".join(lines[1:]) + "\n", encoding="utf-8")
        expect_nonzero("integrity:omitted_entry", "integrity", "hash_check", [str(pk / "integrity.py")], pk, "omitted entry")

        pk = make_pkg_copy("duplicate")
        lines = (pk / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        (pk / "SHA256SUMS").write_text("\n".join([lines[0]] + lines) + "\n", encoding="utf-8")
        expect_nonzero("integrity:duplicate_entry", "integrity", "hash_check", [str(pk / "integrity.py")], pk, "repeated path")

        pk = make_pkg_copy("malformed")
        lines = (pk / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        (pk / "SHA256SUMS").write_text("not-a-valid-line\n" + "\n".join(lines) + "\n", encoding="utf-8")
        expect_nonzero("integrity:malformed_line", "integrity", "hash_check", [str(pk / "integrity.py")], pk, "malformed entry")

        pk = make_pkg_copy("escaping")
        lines = (pk / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        (pk / "SHA256SUMS").write_text(("0" * 64) + "  ../escape.py\n" + "\n".join(lines) + "\n", encoding="utf-8")
        expect_nonzero("integrity:escaping_path", "integrity", "hash_check", [str(pk / "integrity.py")], pk, ("escaping", "unsafe", "unexpected"))

        pk = make_pkg_copy("absolute")
        lines = (pk / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        (pk / "SHA256SUMS").write_text(("0" * 64) + "  /etc/passwd\n" + "\n".join(lines) + "\n", encoding="utf-8")
        expect_nonzero("integrity:absolute_path", "integrity", "hash_check", [str(pk / "integrity.py")], pk, ("unsafe", "escaping", "unexpected"))

        pk = make_pkg_copy("backslash")
        lines = (pk / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        (pk / "SHA256SUMS").write_text(("0" * 64) + "  arith_core\\linalg.py\n" + "\n".join(lines) + "\n", encoding="utf-8")
        expect_nonzero("integrity:backslash_path", "integrity", "hash_check", [str(pk / "integrity.py")], pk, ("unsafe", "backslash", "malformed", "unexpected"))

        pk = make_pkg_copy("missing")
        (pk / "README.md").unlink()
        expect_nonzero("integrity:missing_file", "integrity", "hash_check", [str(pk / "integrity.py")], pk, "missing file")

        pk = make_pkg_copy("altered")
        (pk / "README.md").write_text((pk / "README.md").read_text(encoding="utf-8") + "\ntampered\n", encoding="utf-8")
        expect_nonzero("integrity:altered_file", "integrity", "hash_check", [str(pk / "integrity.py")], pk, "digest mismatch")

        pk = make_pkg_copy("unlisted")
        (pk / "arith_core" / "extra_planted.py").write_text("x = 1\n", encoding="utf-8")
        expect_nonzero("integrity:unlisted_file", "integrity", "hash_check", [str(pk / "integrity.py")], pk, "unlisted file")

        # 3. Certificate mutations in rebuild (incl. downstream-only misbinding!)
        def certs_copy(tag, edit):
            d = td / ("certs_" + tag)
            d.mkdir()
            for k in (2, 3, 4):
                shutil.copy(data / "certs" / f"CERTS_rank{k}.json", d)
            f = d / "CERTS_rank4.json"
            obj = json.loads(f.read_bytes())
            edit(obj["certificates"])
            f.write_text(json.dumps(obj), encoding="utf-8")
            return d

        d = certs_copy("missing", lambda cs: cs.pop(_pos(cs, ROW4)[0]))
        expect_nonzero("certs:missing", "coverage_binding", "math_invariant",
                       [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", "4", "--certs", str(d), "--types", ROW4],
                       pkg, "generated module without certificate")

        d = certs_copy("dup", lambda cs: cs.append(copy.deepcopy(cs[_pos(cs, ROW4)[0]])))
        expect_nonzero("certs:duplicated", "coverage_binding", "math_invariant",
                       [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", "4", "--certs", str(d), "--types", ROW4],
                       pkg, "certificate bound twice")

        def edit_misbound_mod(cs):
            z = cs[_pos(cs, ROW4)[0]]
            z["M_pow"] = [[str(2 * Fr(x)) for x in r] for r in z["M_pow"]]

        d = certs_copy("mismod", edit_misbound_mod)
        expect_nonzero("certs:misbound_module", "coverage_binding", "math_invariant",
                       [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", "4", "--certs", str(d), "--types", ROW4],
                       pkg, "not a generated module of its row")

        # Downstream-only test: swap a genuinely VALID certificate (passes standalone cert_check!) onto another row!
        raw_c4 = json.loads((data / "certs" / "CERTS_rank4.json").read_bytes())["certificates"]
        swapped_cert = copy.deepcopy(raw_c4[_pos(raw_c4, ROW4)[0]])
        swap_file = td / "valid_cert_for_swap.json"
        swap_file.write_text(json.dumps({"certificates": [swapped_cert]}), encoding="utf-8")
        c_early, out_early = _run([str(pkg / "reader.py"), "--verify-cert", str(swap_file)], pkg)
        def edit_swap_row(cs):
            i = _pos(cs, ROW4)[0]
            j = _pos(cs, ROW4_ALT)[0]
            cs[i]["id"] = cs[j]["id"]
        d = certs_copy("misrow_downstream", edit_swap_row)
        c_late, out_late = _run(
            [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", "4", "--certs", str(d), "--types", ROW4 + "|" + ROW4_ALT],
            pkg,
        )
        ok_ds = (c_early == 0) and (c_late != 0) and any(
            m in out_late for m in ("not a generated module", "not the row operator", "generated module without certificate")
        )
        record("downstream:valid_cert_wrong_row", "downstream_only", "math_invariant", ok_ds,
               f"standalone_exit={c_early}, rebuild_exit={c_late}")

        # 4. Reference key & row-count mutations (missing type/row, duplicate, damaged uniqueness count/digest)
        def refs_copy(tag, fname, edit):
            d = td / ("refs_" + tag)
            shutil.copytree(data / "reference", d)
            f = d / fname
            obj = json.loads(f.read_bytes())
            edit(obj)
            f.write_text(json.dumps(obj), encoding="utf-8")
            return d

        for n, target in ((4, ROW4), (5, ROW5)):
            d = refs_copy(f"miss_{n}", f"KEYS_rank{n}.json", lambda o, t=target: o["rows"].remove(next(r for r in o["rows"] if r["row"].startswith(t + " | "))))
            expect_nonzero(f"keys{n}:missing_row", "missing_type", "digest_check",
                           [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", str(n), "--refs", str(d), "--types", target],
                           pkg, f"row missing from KEYS_rank{n}")

            d = refs_copy(f"dup_{n}", f"KEYS_rank{n}.json", lambda o, t=target: o["rows"].append(copy.deepcopy(next(r for r in o["rows"] if r["row"].startswith(t + " | ")))))
            expect_nonzero(f"keys{n}:duplicated_row", "uniqueness_count", "digest_check",
                           [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", str(n), "--refs", str(d), "--types", target],
                           pkg, "duplicated reference row")

            def bad_dg(o, t=target):
                row = next(r for r in o["rows"] if r["row"].startswith(t + " | ") and r["count"])
                row["keys_sha256"] = "f" * 64

            d = refs_copy(f"dg_{n}", f"KEYS_rank{n}.json", bad_dg)
            expect_nonzero(f"keys{n}:altered_digest", "uniqueness_count", "digest_check",
                           [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", str(n), "--refs", str(d), "--types", target],
                           pkg, "module keys differ from the reference")

            def bad_cnt(o, t=target):
                row = next(r for r in o if r["row"].startswith(t + " | "))
                row["stats"]["index2"] += 1

            d = refs_copy(f"rcnt_{n}", f"ROWS_rank{n}.json", bad_cnt)
            expect_nonzero(f"rows{n}:damaged_count", "uniqueness_count", "math_invariant",
                           [str(pkg / "reader.py"), "--rebuild", "--workers", "1", "--ranks", str(n), "--refs", str(d), "--types", target],
                           pkg, f"ROWS_rank{n} disagrees")

        # 5. Sign and primitive-condition adverse tests (direct in-process calls on synthetic inputs)
        code, out = _run(
            [
                "-c",
                f"import sys; sys.path.insert(0, {str(pkg)!r}); "
                "from arith_core import sample_check as cc, prime_checks as P; "
                # odd label
                "r1 = cc.check_pair({'G': [[3,0,-1,2,2],[0,8,-4,-2,0],[-1,-4,5,0,0],[2,-2,0,5,0],[2,0,0,0,4]], 'a': [1,0,0,0,0], 'b': [1,1,0,0,1]}); "
                "assert r1['valid_label'] is False; "
                # zero label vector
                "r2 = cc.check_pair({'G': [[10,3],[3,18]], 'a': [0,0], 'b': [1,0]}); "
                "assert r2['valid_label'] is False; "
                # non-primitive congruence row mod 7
                "r3 = cc.check_mod_k({'G': [[10,3],[3,18]], 'k': 7, 'rows': [[0,0],[1,5]]}); "
                "assert r3['primitive_rows'] is False; "
                # non-primitive congruence row mod 4 (gcd(2,4)=2)
                "r4 = cc.check_mod_k({'G': [[10,3],[3,18]], 'k': 4, 'rows': [[2,2],[1,1]]}); "
                "assert r4['primitive_rows'] is False; "
                # trace-zero corner at p=7 has adj(A)=-A and same kernel
                "zs = [(v, A) for v, A, _ in P.rotations(7) if 0 < v[3] < v[2] < v[4] and v[0] == 0]; "
                "assert len(zs) == 1 and P.adj(zs[0][1]) == P.scale(zs[0][1], -1); "
                "assert P.rows_mod_p(zs[0][1], 7) == P.rows_mod_p(P.adj(zs[0][1]), 7); "
                "print('OK_SIGN_PRIM')",
            ],
            pkg,
        )
        record("sign_and_primitive_conditions", "sign_primitive", "math_invariant", code == 0 and "OK_SIGN_PRIM" in out, f"exit={code}")

        # 6. Downstream-only: genuine G-isometry that fails mark transport (passes Gram & det checks, fails K1->K2!)
        code, out = _run(
            [
                "-c",
                f"import sys; sys.path.insert(0, {str(pkg)!r}); "
                "from arith_core import sample_check as cc; "
                "G = [[10,3],[3,18]]; "
                "W_bad = [[-1,0],[0,-1]]; "  # -I is a genuine isometry of G, fixes K1 != K2!
                "assert cc.gram(cc.frac_matrix(W_bad), cc.frac_matrix(G)) == cc.frac_matrix(G); "
                "r = cc.check_mod_k({'G': G, 'k': 7, 'rows': [[1,4],[1,5]], 'witness': W_bad}); "
                "assert r['index_K1'] == '7' and r['index_K2'] == '7' and r['witness_is_isometry_K1_to_K2'] is False; "
                "print('OK_DOWNSTREAM_WIT')",
            ],
            pkg,
        )
        record("downstream:isometry_wrong_transport", "downstream_only", "math_invariant", code == 0 and "OK_DOWNSTREAM_WIT" in out, f"exit={code}")

        # 7. Sample expectation mismatch, missing sample, duplicated sample
        s171 = json.loads((data / "samples" / "rank2_index7_det171.json").read_bytes())
        s99 = json.loads((data / "samples" / "rank3_index5_det99.json").read_bytes())
        bad_s = copy.deepcopy(s171)
        bad_s["expect"] = s99["expect"]
        bad_sp = td / "misbound_171.json"
        bad_sp.write_text(json.dumps(bad_s), encoding="utf-8")
        expect_nonzero("sample:misbound_expectation", "wrong_transport", "math_invariant",
                       [str(pkg / "reader.py"), "--verify-sample", str(bad_sp)], pkg, "differs from expect")

        pk_ms = make_pkg_copy("miss_sample")
        (pk_ms / "data" / "samples" / "rank3_index5_det99.json").unlink()
        expect_nonzero("sample:missing", "missing_sample", "assertion_check",
                       ["-c", f"import sys; sys.path.insert(0, {str(pk_ms)!r}); import reader; reader._check_samples()"],
                       pk_ms, "expected 21 samples")

        pk_ds = make_pkg_copy("dup_sample")
        shutil.copy(pk_ds / "data" / "samples" / "rank3_index5_det99.json", pk_ds / "data" / "samples" / "rank3_index5_det99_copy.json")
        expect_nonzero("sample:duplicated", "uniqueness_count", "assertion_check",
                       ["-c", f"import sys; sys.path.insert(0, {str(pk_ds)!r}); import reader; reader._check_samples()"],
                       pk_ds, "expected 21 samples")

        # 8. Dropped endpoint in binary rotations + five_small residual & transport mutations
        code, out = _run(
            [
                "-c",
                f"import sys; sys.path.insert(0, {str(pkg)!r}); "
                "from arith_core import prime_checks as P; "
                "full_r = list(P.rotations(5, include_endpoints=True)); "
                "drop_r = list(P.rotations(5, include_endpoints=False)); "
                "assert len(drop_r) < len(full_r); "
                "print('OK_DROP_ENDPT', len(full_r), len(drop_r))",
            ],
            pkg,
        )
        record("primes:dropped_t_endpoint", "dropped_endpoint", "math_invariant", code == 0 and "OK_DROP_ENDPT" in out, f"exit={code}")

        small = json.loads((data / "witnesses" / "five_small.json").read_bytes())
        for kind in ("missing_residual", "duplicated_residual", "misbound_transport"):
            s = copy.deepcopy(small)
            if kind == "missing_residual":
                s["no_forward"].pop()
            elif kind == "duplicated_residual":
                s["no_forward"].append(copy.deepcopy(s["no_forward"][0]))
            else:
                _, m = s["exchanges"][0]
                m[0], m[1] = m[1], m[0]
            src = td / f"five_small_{kind}.json"
            src.write_text(json.dumps(s), encoding="utf-8")
            expect_nonzero(
                f"det400:{kind}",
                "dropped_endpoint" if kind == "missing_residual" else ("uniqueness_count" if kind == "duplicated_residual" else "wrong_transport"),
                "math_invariant",
                ["-c", f"import sys, json; sys.path.insert(0, {str(pkg)!r}); from arith_core import prime_checks as P; P.verify_five(json.loads(open({str(src)!r}).read()), {str(data / 'witnesses')!r})"],
                pkg,
                "AssertionError",
            )

        # 9. Downstream-only: genuine Aut(G) matrix in five_small that preserves Gram & det yet fails mark exchange!
        code, out = _run(
            [
                "-c",
                f"import sys, json; sys.path.insert(0, {str(pkg)!r}); from pathlib import Path; from arith_core import prime_checks as P; "
                f"wd = Path({str(data / 'witnesses')!r}); "
                "s = json.loads((wd / 'five_small.json').read_bytes()); "
                "h_raw, _ = s['exchanges'][0]; "
                "h = P.freeze(h_raw); "
                "k_full = next(k for k, _ in P.cases(400) if k[:7] + k[-1:] == h); "
                "G, g, l, f, r = P.unpack(k_full); "
                "U = P.eye(5); assert abs(P.det(U)) == 1 and P.gram(G, U) == G; "
                "assert P.mod(P.row(l, U)) != f; "
                "s['exchanges'][0] = [h_raw, [[int(i == j) for j in range(5)] for i in range(5)]]\n"
                "try:\n"
                "    P.verify_five(s, wd)\n"
                "    raise SystemExit(0)\n"
                "except AssertionError:\n"
                "    print('OK_DOWNSTREAM_EXCH')",
            ],
            pkg,
        )
        record("downstream:autG_fails_mark_exchange", "downstream_only", "math_invariant", code == 0 and "OK_DOWNSTREAM_EXCH" in out, f"exit={code}")

        # 9b. Damaged uniqueness count in Level 2 reference witness (dropping one survivor at 1156)
        code, out = _run(
            [
                "-c",
                f"import sys, copy, json; sys.path.insert(0, {str(pkg)!r}); from pathlib import Path; from arith_core import level2_checks as L2; "
                f"wd = Path({str(data / 'witnesses')!r}); "
                "ref = json.loads((wd / 'level2_minimum.json').read_bytes()); "
                "bad = copy.deepcopy(ref); bad['totals']['no_swap'] -= 1; "
                "got = L2.minimum_census(34); "
                "assert got == ref and got != bad; "
                "print('OK_L2_UNIQ')",
            ],
            pkg,
        )
        record("level2:damaged_uniqueness_count", "uniqueness_count", "math_invariant", code == 0 and "OK_L2_UNIQ" in out, f"exit={code}")

        # 10. Non-maximal order trap T1b & saturation trap T2 (confirming real math failure modes)
        code, out = _run(
            [
                "-c",
                f"import sys; sys.path.insert(0, {str(pkg)!r}); "
                "from arith_core import traps; "
                "b = traps.t1b(); assert b['trap_index2'] == 0 and b['missed'] == 12; "
                "print('OK_TRAP_T1B')",
            ],
            pkg,
        )
        record("trap:non_maximal_order_loses_12", "dropped_hypothesis", "math_invariant", code == 0 and "OK_TRAP_T1B" in out, f"exit={code}")

        # 11. Level 4 dispatch contract when level4/ is absent (on a temporary copy without level4/)
        pk_nol4 = make_pkg_copy("no_level4")
        shutil.rmtree(pk_nol4 / "level4", ignore_errors=True)
        c_unrun, out_unrun = _run([str(pk_nol4 / "reader.py"), "--level4"], td)
        record("level4:unrun_when_absent", "level4_dispatch", "interface_contract", c_unrun == 0 and '"status": "unrun"' in out_unrun, f"exit={c_unrun}")
        c_req, out_req = _run([str(pk_nol4 / "reader.py"), "--level4", "--require-external"], td)
        record("level4:require_flag_fails_when_absent", "level4_dispatch", "interface_contract", c_req == 2 and '"status": "unrun"' in out_req, f"exit={c_req}")
        c_hlp, out_hlp = _run([str(pkg / "reader.py"), "--level4", "--help"], td)
        record("level4:help_from_outside_cwd", "level4_dispatch", "interface_contract", c_hlp == 0 and "level4" in out_hlp, f"exit={c_hlp}")

        # 12. Invoke reader.py --example and integrity.py from a cwd OUTSIDE the package tree
        c_ex_out, out_ex_out = _run([str(pkg / "reader.py"), "--example"], td)
        record("cwd_outside:example", "portability", "interface_contract", c_ex_out == 0 and "PASS examples" in out_ex_out, f"exit={c_ex_out}")
        c_int_out, out_int_out = _run([str(pkg / "integrity.py")], td)
        record("cwd_outside:integrity", "portability", "hash_check", c_int_out == 0 and "PASS integrity" in out_int_out, f"exit={c_int_out}")

    passed = sum(1 for r in results if r["passed"])
    failed = len(results) - passed
    verdict = "PASS damage" if failed == 0 else "FAIL damage"
    summary = {"verdict": verdict, "total": len(results), "passed": passed, "failed": failed, "cases": results}
    print(json.dumps({"verdict": verdict, "total": len(results), "passed": passed, "failed": failed}), flush=True)
    return summary, 0 if failed == 0 else 1
