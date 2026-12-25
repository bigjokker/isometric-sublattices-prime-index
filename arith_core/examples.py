"""Human-readable worked examples on literal coordinates.

All checks are recomputed live from literal matrices using only the standalone cert_check
and sample_check modules (no hull_engine imports). Clearly distinguishes live computation
from archived reference lookups.
"""
import json
from fractions import Fraction as Fr
from pathlib import Path
from . import cert_check as ct
from . import sample_check as cc

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def _fmt_mat(M):
    return "[" + "; ".join("[" + ", ".join(str(x) for x in r) + "]" for r in M) + "]"


def _rank2_index7_example():
    H = cc.frac_matrix([[10, 3], [3, 18]])
    B = cc.frac_matrix([[3, -1], [1, 2]])
    D = cc.frac_matrix([[3, 2], [-2, 1]])
    assert cc.det(B) == 7 and cc.det(D) == 7
    r1, r2 = [1, 4], [1, 5]
    # Verify both bases lie in their stated congruence kernels mod 7
    assert all((r1[0] * B[0][j] + r1[1] * B[1][j]) % 7 == 0 for j in range(2))
    assert all((r2[0] * D[0][j] + r2[1] * D[1][j]) % 7 == 0 for j in range(2))
    assert (r1[0] * B[0][0] + r1[1] * B[1][0]) % 7 == 0
    assert (r2[0] * B[0][0] + r2[1] * B[1][0]) % 7 != 0
    GB = cc.gram(B, H)
    GD = cc.gram(D, H)
    assert GB == GD == cc.frac_matrix([[126, 21], [21, 70]])
    T_fwd = cc.mul(D, cc.inv(B))  # maps B-lattice -> D-lattice
    T_rev = cc.mul(B, cc.inv(D))  # maps D-lattice -> B-lattice
    assert T_fwd == cc.frac_matrix([[Fr(4, 7), Fr(9, 7)], [Fr(-5, 7), Fr(1, 7)]])
    assert cc.gram(T_fwd, H) == H and cc.same(cc.mul(T_fwd, B), D)
    assert cc.same(cc.mul(T_rev, D), B)
    # Show U = 7 * T_rev vs adj(U)/7 = T_fwd relationship
    U = [[int(7 * x) for x in r] for r in T_rev]
    adjU = [[U[1][1], -U[0][1]], [-U[1][0], U[0][0]]]
    assert [[Fr(x, 7) for x in r] for r in adjU] == T_fwd
    # Complete Aut(H) and nonconjugacy via standalone sample_check
    res = cc.check_mod_k({"G": [[10, 3], [3, 18]], "k": 7, "rows": [r1, r2]})
    assert res["det_G"] == "171" and res["aut_G"] == 2 and res["iso_K1_to_K2"] == 2
    assert res["distinct"] and not res["conjugate_under_Aut"]
    # Shortest vectors of H: ±(1, 0) of norm 10
    sv = cc.short_vectors([[10, 3], [3, 18]], 10)
    assert sorted(v for v, _ in sv) == [(-1, 0), (1, 0)]
    return {
        "name": "rank2_index7_det171",
        "source_mode": "computed live from literal coordinates (no archived list used)",
        "H": [[10, 3], [3, 18]],
        "B_cols": [[3, -1], [1, 2]],
        "D_cols": [[3, 2], [-2, 1]],
        "common_gram": [[126, 21], [21, 70]],
        "transport_B_to_D": [[str(x) for x in r] for r in T_fwd],
        "transport_D_to_B": [[str(x) for x in r] for r in T_rev],
        "shortest_vectors": [list(v) for v, _ in sorted(sv)],
        "sample_check": res,
    }


def _eisenstein_cycle_example(data_dir):
    # Load archived positive witness from data/certs/CERTS_rank4.json, then verify live from scratch
    cert_path = Path(data_dir) / "certs" / "CERTS_rank4.json"
    certs = json.loads(cert_path.read_bytes())["certificates"]
    z = next(c for c in certs if c["id"] == "x^2+2x+4 * x^2+2x+4 | classes 0 #0")
    g = [[Fr(x) for x in r] for r in z["g"]]
    h = [[Fr(x) for x in r] for r in z["h"]]
    assert z["kind"] == "cycle" and g == h
    n = 4
    h2 = ct.mm(h, h)
    assert all(h2[i][j] + h[i][j] + (i == j) == 0 for i in range(n) for j in range(n))
    forms = ct.g_invariant_forms(g)
    ok, msg = ct.check(z)
    assert ok and len(forms) == 4
    return {
        "name": "rank4_pure_eisenstein_cycle",
        "source_mode": "witness read from data/certs/CERTS_rank4.json; all checks recomputed live by standalone cert_check",
        "id": z["id"],
        "g_equals_h": True,
        "dim_invariant_forms": len(forms),
        "verdict": msg,
        "h": z["h"],
    }


def _rank2_exchange_example(data_dir):
    cert_path = Path(data_dir) / "certs" / "CERTS_rank2.json"
    certs = json.loads(cert_path.read_bytes())["certificates"]
    z = next(c for c in certs if c["id"] == "x^2+3x+4 | classes 0 #0")
    g = [[Fr(x) for x in r] for r in z["g"]]
    h = [[Fr(x) for x in r] for r in z["h"]]
    P = [[Fr(x) for x in r] for r in z["P"]]
    beta = [[2 * x for x in r] for r in g]
    assert (beta[0][0] + beta[1][1], ct.determinant(beta)) == (-3, 4)
    hg = ct.mm(h, g)
    assert hg == [[Fr(-1), Fr(3)], [Fr(0), Fr(1)]] and abs(ct.determinant(hg)) == 1
    assert ct.mm(ct.T(h), ct.mm(P, h)) == P
    ok, msg = ct.check(z)
    assert ok
    neg = next(c for c in certs if c["id"] == "x^2+3x+4 | classes 0 #0 NEG g-as-exchange")
    nok, nmsg = ct.check(neg)
    assert not nok and nmsg == "h F != C"
    return {
        "name": "rank2_ordinary_exchange",
        "source_mode": "witness read from data/certs/CERTS_rank2.json; recomputed live by standalone cert_check",
        "id": z["id"],
        "g": z["g"],
        "h": z["h"],
        "P": z["P"],
        "verdict": msg,
        "negative_control_rejected": nmsg,
    }


def _level3_det400_example():
    G = cc.frac_matrix([
        [3, 0, -1, 2, 2],
        [0, 8, -4, -2, 0],
        [-1, -4, 5, 0, 0],
        [2, -2, 0, 5, 0],
        [2, 0, 0, 0, 4],
    ])
    a, b = [0, 1, 0, 0, 1], [1, 1, 0, 0, 1]
    lat = cc.pair_lattices(a, b)
    fw = cc.isometries(lat["C"], lat["F"], G)
    gw = cc.frac_matrix([[0, -2, 0, 0, 0], [Fr(1, 2), 0, 0, 0, 0], [0, 0, 0, -1, 0], [0, 0, 1, 0, 0], [Fr(1, 2), 1, 0, 0, 1]])
    assert len(fw) == 2 and any(f == gw for f in fw)
    assert cc.det(G) == 400 and cc.det(cc.gram(lat["S"], G)) == 100 and cc.det(cc.gram(lat["I"], G)) == 1600
    Kp = cc.mul(cc.inv(gw), lat["I"])
    assert not cc.same(Kp, lat["I"]) and not cc.same(cc.mul(gw, lat["I"]), lat["I"])
    # Wrong mark negative control (a = 00100 is valid even, but not Level 3)
    wrong = cc.check_pair({
        "G": [[3, 0, -1, 2, 2], [0, 8, -4, -2, 0], [-1, -4, 5, 0, 0], [2, -2, 0, 5, 0], [2, 0, 0, 0, 4]],
        "a": [0, 0, 1, 0, 0],
        "b": [1, 1, 0, 0, 1],
    })
    assert wrong["valid_label"] and wrong["level"] != "L3"
    return {
        "name": "rank5_det400_level3",
        "source_mode": "computed live from literal parent Gram and label (no archived list used)",
        "det_P": 400,
        "det_S": 100,
        "det_I": 1600,
        "iso_C_to_F": 2,
        "g": [[str(x) for x in r] for r in gw],
        "wrong_mark_level": wrong["level"],
        "wrong_mark_iso_C_to_F": wrong["iso_C_to_F"],
    }


def run(data_dir, print_text=True):
    ex1 = _rank2_index7_example()
    ex2 = _rank2_exchange_example(data_dir)
    ex3 = _eisenstein_cycle_example(data_dir)
    ex4 = _level3_det400_example()
    if print_text:
        print("=== 1. Rank 2, index 7, determinant 171 (LIVE, no archive needed) ===")
        print("  H =", ex1["H"])
        print("  B (ker x+4y=0 mod 7, cols) =", ex1["B_cols"])
        print("  D (ker x+5y=0 mod 7, cols) =", ex1["D_cols"])
        print("  B^T H B = D^T H D =", ex1["common_gram"])
        print("  D B^{-1} (B -> D) =", ex1["transport_B_to_D"])
        print("  B D^{-1} (D -> B) =", ex1["transport_D_to_B"], " (note: D B^{-1} = adj(7 * B D^{-1}) / 7)")
        print("  Shortest vectors of H (norm 10):", ex1["shortest_vectors"], "=> Aut(H) = {+-I}, order", ex1["sample_check"]["aut_G"])
        print("  Iso(K1 -> K2) order:", ex1["sample_check"]["iso_K1_to_K2"], "| conjugate under Aut(H):", ex1["sample_check"]["conjugate_under_Aut"])
        print("=== 2. Rank 2 ordinary exchange, type x^2+3x+4 (witness from data/certs, checked LIVE) ===")
        print(" ", ex2["id"], "->", ex2["verdict"])
        print("  g =", _fmt_mat(ex2["g"]), "| h =", _fmt_mat(ex2["h"]))
        print("  Negative control (claiming g is an exchange) rejected:", ex2["negative_control_rejected"])
        print("=== 3. Rank 4 pure Eisenstein cycle (witness from data/certs, checked LIVE) ===")
        print(" ", ex3["id"], "->", ex3["verdict"], "| h = g, h^2 + h + I = 0")
        print("  dim F(g) =", ex3["dim_invariant_forms"], "| h =", _fmt_mat(ex3["h"]))
        print("=== 4. Rank 5 Level 3 pair at determinant 400 (LIVE, no archive needed) ===")
        print("  det(P) = det(C) = det(F) = 400, det(S) = 100, det(I) = 1600")
        print("  Iso(C -> F) = {+-g}, no exchange, both move I; g^{-1}I != I")
        print("  g =", _fmt_mat(ex4["g"]))
        print("  Wrong even mark a=00100 on same parent -> level", ex4["wrong_mark_level"], "(iso count", ex4["wrong_mark_iso_C_to_F"], ")")
        print("=== 5. Rank 5 family, h = 3 through 13 (short-vector signatures) ===")
    from arith_core.family import verify
    counts = verify()
    if print_text:
        print("  Counts of antipodal pairs (C, P):", counts)
        print("PASS examples")
    return {"family_counts": counts, "rank2_index7": ex1, "rank2_exchange": ex2, "eisenstein_cycle": ex3, "det400_level3": ex4}
