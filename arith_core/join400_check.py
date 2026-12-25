"""Unordered-kernel join checks at determinant 400 in rank five, for both members C and F.

Uses only the standalone sample_check module (exact rationals, complete isometry enumeration).
Derived from the prior internal join400 verification script (MIT license).
"""
from math import gcd
from . import sample_check as cc

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def run():
    G = cc.frac_matrix([
        [3, 0, -1, 2, 2],
        [0, 8, -4, -2, 0],
        [-1, -4, 5, 0, 0],
        [2, -2, 0, 5, 0],
        [2, 0, 0, 0, 4],
    ])
    a, b = [0, 1, 0, 0, 1], [1, 1, 0, 0, 1]
    lat = cc.pair_lattices(a, b)
    C, F, I, S, P = lat["C"], lat["F"], lat["I"], lat["S"], lat["P"]
    mul, inv, same, inside, det = cc.mul, cc.inv, cc.same, cc.inside, cc.det
    n = len(G)
    rec = {}

    def gram_det(B):
        return det(cc.gram(B, G))

    def integral(B):
        return all(x.denominator == 1 for r in cc.gram(B, G) for x in r)

    def index(Bsub, Bsup):
        assert inside(Bsub, Bsup)
        return abs(det(Bsub) / det(Bsup))

    def cap(B1, B2):
        d1, d2 = cc.tr(inv(B1)), cc.tr(inv(B2))
        den = 1
        for r in d1 + d2:
            for x in r:
                den = den * x.denominator // gcd(den, x.denominator)
        gens = [[int(d1[i][j] * den) for i in range(n)] for j in range(n)] + \
               [[int(d2[i][j] * den) for i in range(n)] for j in range(n)]
        Ssum = [[x / den for x in r] for r in cc.basis_of(gens)]
        return cc.tr(inv(Ssum))

    # J1
    fw = cc.isometries(C, F, G)
    assert len(fw) == 2
    g = fw[0]
    neg = [[-x for x in r] for r in g]
    assert any(h == neg for h in fw)
    assert not any(same(mul(h, F), C) for h in fw), "exchange found"
    assert not any(same(mul(h, I), I) for h in fw), "a forward map fixes I"
    autC, autF, autP = (cc.isometries(X, X, G) for X in (C, F, P))
    autS, autI = cc.isometries(S, S, G), cc.isometries(I, I, G)
    E = cc.eye(n)
    minus = [[-x for x in r] for r in E]
    assert len(autC) == 2 and len(autF) == 2 and len(autP) == 8
    assert all(h in (E, minus) for h in autC + autF)
    rec["J1"] = {
        "iso_C_to_F": len(fw), "exchanges": 0, "fixing_I": 0,
        "aut_C": len(autC), "aut_F": len(autF), "aut_P": len(autP),
        "aut_S": len(autS), "aut_I": len(autI),
        "g": [[str(x) for x in r] for r in g],
    }
    gi = inv(g)
    # J2: member C
    KpC = mul(gi, I)
    assert not same(KpC, I) and index(I, C) == 2 and index(KpC, C) == 2
    assert same(cap(C, mul(gi, C)), KpC) and same(cap(C, F), I)
    for h in fw:
        assert same(mul(inv(h), I), KpC), "g^{-1}I depends on sign of g"
    assert not any(same(mul(u, I), KpC) or same(mul(u, KpC), I) for u in autC)
    rec["J2"] = {
        "member": "C", "index_K": 2, "index_Kprime": 2, "distinct": True,
        "same_for_plus_minus_g": True, "conjugate_in_AutC": False,
        "iso_K_to_Kprime": len(cc.isometries(I, KpC, G)),
    }
    # J3: member F
    KpF = mul(g, I)
    assert not same(KpF, I) and index(KpF, F) == 2 and same(cap(F, mul(g, F)), KpF)
    for h in fw:
        assert same(mul(h, I), KpF)
    assert not any(same(mul(u, I), KpF) or same(mul(u, KpF), I) for u in autF)
    rec["J3"] = {
        "member": "F", "index_K": 2, "index_Kprime": 2, "distinct": True,
        "same_for_plus_minus_g": True, "conjugate_in_AutF": False,
        "iso_K_to_Kprime": len(cc.isometries(I, KpF, G)),
    }
    # J4: interchange reverses order
    back = cc.isometries(F, C, G)
    assert len(back) == 2
    for h in back:
        assert same(mul(h, I), KpC) and same(mul(h, KpF), I)
    assert not [u for u in autC if same(mul(u, I), KpC) and same(mul(u, KpC), I)]
    rec["J4"] = {
        "iso_F_to_C": len(back), "all_reverse_order": True,
        "unordered_marked_F_isometric_to_C": True, "ordered_C_pair_swappable_in_AutC": False,
    }
    # J5: ordered members
    assert not [h for h in fw if same(mul(h, F), C)]
    rec["J5"] = {"ordered_member_classes": 2, "unordered_member_classes": 1}
    # J6: integrality and determinants
    dets = {k: str(gram_det(X)) for k, X in (("P", P), ("C", C), ("F", F), ("I", I), ("S", S))}
    ints = {k: integral(X) for k, X in (("P", P), ("C", C), ("F", F), ("I", I), ("S", S))}
    assert dets == {"P": "400", "C": "400", "F": "400", "I": "1600", "S": "100"}, dets
    assert all(ints.values()), ints
    rec["J6"] = {"det": dets, "integral": ints}
    rec["result"] = "PASS"
    return rec
