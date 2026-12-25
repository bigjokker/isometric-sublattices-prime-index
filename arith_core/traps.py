"""Arithmetic trap tests for maximal orders and saturation (coverage lemma).

T1a: brute-force p-maximality on all 63 nonlinear factor fields for every p with p^2 | disc(O).
T1b: replacing the maximal order by Z[2i] on (x^2+4)^2 loses all 12 index-two lattices.
T2 : dropping saturation on (x^2+3x+4)(x^2+4) creates 72 false failures, all restored on re-hulling.
Derived from the prior internal arithmetic engine (MIT license).
"""
from fractions import Fraction as Fr
from . import linalg as L
from . import fields as NF
from . import classes as CL
from . import hull_engine as E
from . import weil_types as T

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def t1a():
    out = []
    for f in T.factor_list():
        if f[0] == "L":
            continue
        fd = CL.FieldData(T.fac_poly(f))
        F = fd.F
        d = fd.disc
        res = {"factor": T.fac_name(f), "disc": int(d), "primes_tested": []}
        for p, e in sorted(NF.prime_factors(d).items()):
            if e < 2:
                continue
            bad = 0
            tested = 0
            for v in NF.projective_points(F.n, p):
                x = [sum(Fr(v[j], p) * fd.Ocols[j][r] for j in range(F.n)) for r in range(F.n)]
                tested += 1
                if NF.is_integral_element(F, x):
                    bad += 1
            res["primes_tested"].append({"p": p, "points": tested, "integral_found": bad})
        res["ok"] = all(t["integral_found"] == 0 for t in res["primes_tested"])
        out.append(res)
    return out


def t1b():
    Ttype = [t for t in T.types_rank(4) if [T.fac_name(f) for f in t] == ["x^2+4", "x^2+4"]][0]
    good = E.run_type_unpruned(Ttype)[0]["stats"]
    f = Ttype[0]
    fd = CL.FieldData(T.fac_poly(f))
    fd.O = fd.A0
    fd.Oi = L.inv(fd.O)
    fd.Ocols = NF.basis_cols(fd.O)
    fd.reps = [L.ident(2)]
    fd.members = []
    E.FIELD_CACHE[f] = fd
    try:
        R = E.Row(Ttype, (0,))
        Ms = R.enumerate_M()
        idx2 = [M for M in Ms if R.saturated(M) and R.index_g(M) == 2]
    finally:
        del E.FIELD_CACHE[f]
    return {
        "type": "(x^2+4)^2",
        "maximal_order_stats": good,
        "trap_order": "Z[beta,beta'] = Z[2i]",
        "trap_N": R.N,
        "trap_enumerated": len(Ms),
        "trap_index2": len(idx2),
        "missed": good["index2"] - len(idx2),
    }


def t2(type_names):
    out = []
    for names in type_names:
        Ttype = [t for t in T.types_rank(4) if [T.fac_name(f) for f in t] == names][0]
        for ct in E.class_tuples(Ttype):
            R = E.Row(Ttype, ct)
            R.compute_U()
            Ms = R.enumerate_M()
            rec = {
                "type": names,
                "classes": list(ct),
                "unsaturated_index2": 0,
                "unsat_no_witness_in_U_Lambda": 0,
                "rehulled_with_witness": 0,
                "rehulled_no_witness": 0,
            }
            for M in Ms:
                if R.saturated(M) or R.index_g(M) != 2:
                    continue
                rec["unsaturated_index2"] += 1
                d = R.decide(M)
                if d["E"] or d["Cy"]:
                    continue
                rec["unsat_no_witness_in_U_Lambda"] += 1
                n = R.dim
                gens = []
                for G in R.OA_gens:
                    GM = L.mmul(G, M)
                    gens.extend([L.col(GM, j) for j in range(n)])
                Lp = L.lattice_cols([[int(x) for x in v] for v in gens])
                auts, _ = L.automorphisms(Lp, R.Q0)
                Up = [a for a in auts if all(L.mmul(L.tr(a), L.mmul(B, a)) == B for B in R.forms)]
                ok = False
                gM = L.mmul(R.g, M)
                Kp = E.lat_cap(M, gM)
                for a in Up:
                    if not E.contained_in(L.mmul(a, M), M):
                        continue
                    h = L.mmul(R.g, a)
                    if E.contained_in(L.mmul(h, gM), M):
                        ok = True
                        break
                    h2 = L.mmul(h, h)
                    if all(h2[i][j] + h[i][j] + int(i == j) == 0 for i in range(n) for j in range(n)) or all(
                            h2[i][j] - h[i][j] + int(i == j) == 0 for i in range(n) for j in range(n)):
                        if E.contained_in(L.mmul(h, Kp), Kp):
                            ok = True
                            break
                rec["rehulled_with_witness" if ok else "rehulled_no_witness"] += 1
            out.append(rec)
    return out


def run_all():
    a = t1a()
    assert len(a) == 63 and all(r["ok"] for r in a), "T1a maximality check failed"
    tested = sum(len(r["primes_tested"]) for r in a)
    b = t1b()
    assert b["maximal_order_stats"]["index2"] == 12 and b["trap_index2"] == 0 and b["missed"] == 12, b
    c = t2([["x^2+3x+4", "x^2+4"]])
    tot = {
        k: sum(r[k] for r in c)
        for k in ("unsaturated_index2", "unsat_no_witness_in_U_Lambda", "rehulled_with_witness", "rehulled_no_witness")
    }
    assert tot == {
        "unsaturated_index2": 135,
        "unsat_no_witness_in_U_Lambda": 72,
        "rehulled_with_witness": 72,
        "rehulled_no_witness": 0,
    }, tot
    return {"fields": len(a), "ramified_primes_tested": tested, "T1b": b, "T2": tot}
