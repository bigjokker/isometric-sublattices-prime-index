"""Marked-family checks (standard library, exact): normalization, maps, configurations, reduction of slopes, the
slope census, negative controls, the eleven points, the transport at 784, the parent at 1600, the weights.

Every function returns one record {"id", "claims", "kind", "passed", "detail"}.  Data can be overridden by keyword,
so that level4.damage can show that each check fails on damaged data.
"""
import itertools
from fractions import Fraction as Fr

from . import families as F
from .exact import (add, as_text, col, columns, contains, det, diag, eye, hnf_rows, index_in, integral, inv, label_members,
                    lattice_key, lattice_meet, lattice_sum, minimum, mul, qf, same_lattice, scal, slope_map,
                    rational_fixed_points, tr, unimodular)


def record(cid, claims, passed, **detail):
    return {"id": cid, "claims": claims, "kind": "MATH", "passed": bool(passed), "detail": detail}


def normalization(H0=F.H0, H1=F.H1, N=F.N, N2=F.N2_PAPER):
    """the paper's (2N, H0, H1) against IndexTwo's (N, A, X); integrality, determinant and positivity"""
    a = N2 == scal(2, N)
    b = mul(tr(N), F.A, N) == H0 and mul(tr(N), F.X, N) == H1
    c = det(N) == 1 and abs(det(F.R)) == 1
    pairs = [[int(H0[i][j]), int(H1[i][j])] for i in range(4) for j in range(i, 4)] if integral(H0) and integral(H1) else []
    d = bool(pairs) and hnf_rows(pairs, 2) == hnf_rows([[4, 0], [2, 2]], 2)
    pts = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (3, -1), (1, 5), (4, 7)]
    H = lambda u, v: scal(Fr(1, 4), add(scal(u, H0), scal(v, H1)))
    e = all(det(H(u, v)) == Fr(20 * u * u + 5 * u * v - v * v, 2) ** 2 for u, v in pts)
    e2 = all(det(add(scal(s, F.A), scal(t, F.X))) == 64 * (20 * s * s + 5 * s * t - t * t) ** 2 for s, t in pts)
    minors = [det([r[:k] for r in H0[:k]]) for k in range(1, 5)]
    neg = next((x for x in itertools.product(range(-2, 3), repeat=4) if qf(H1, [Fr(y) for y in x]) < 0), None)
    f = all(m > 0 for m in minors) and neg is not None
    return record("L4.normalization", ["sec:l4", "thm:hier(3)", "cor:det"], a and b and c and d and e and e2 and f,
                  twoN_equals_2N=a, H0_H1_are_NtAN_NtXN=b, detN_is_1=c, integral_iff_u_eq_v_mod2=d,
                  det_formula_paper=e, det_formula_IndexTwo=e2, H0_positive_definite=all(m > 0 for m in minors),
                  H1_negative_vector=list(neg) if neg else None,
                  scale="the paper's 105 parent is one quarter of IndexTwo's N^T(sA+tX)N at (s,t)=(u,v)")


def period_maps(U=F.U, V=F.V, H=F.H, K=F.K):
    """U, V preserve each member and the parent; their pullbacks are H and K"""
    out, ok = {}, True
    for name, g, printed in (("U", U, H), ("V", V, K)):
        sq = mul(g, g) == scal(-1, eye(4))
        keep = unimodular(g) and unimodular(mul(inv(F.R), g, F.R)) and unimodular(mul(inv(F.N), g, F.N))
        a2, x2 = mul(tr(g), F.A, g), mul(tr(g), F.X, g)
        p = a2[0][0] / F.A[0][0]
        q = (a2[0][1] - p * F.A[0][1]) / F.X[0][1]
        r = x2[0][0] / F.A[0][0]
        s = (x2[0][1] - r * F.A[0][1]) / F.X[0][1]
        exact = a2 == add(scal(p, F.A), scal(q, F.X)) and x2 == add(scal(r, F.A), scal(s, F.X))
        pull = [[p, r], [q, s]]
        good = sq and keep and exact and pull == printed
        ok &= good
        out[name] = {"square_is_minus_identity": sq, "preserves_both_members_and_parent": keep,
                     "pullback_on_(u,v)": as_text(pull), "equals_printed": pull == printed}
    return record("L4.period_maps", ["sec:l4", "thm:hier(3)"], ok, **out)


def configurations(N=F.N, a105=F.A105, b105=F.B105, Ncs=F.N_CS, acs=F.ACS, bcs=F.BCS):
    """the third lattice of each model is the printed parent, and the printed labels give the model members"""
    L1, L2 = eye(4), F.R
    I, S = lattice_meet(L1, L2), lattice_sum(L1, L2)
    m105 = (index_in(L1, I) == 2 and index_in(L2, I) == 2 and contains(N, I) and contains(S, N) and index_in(N, I) == 2
            and not same_lattice(N, L1) and not same_lattice(N, L2))
    C, Fm, Kk = label_members(N, a105, b105)
    lab105 = same_lattice(Kk, I) and {lattice_key(columns(C), 4)[1], lattice_key(columns(Fm), 4)[1]} == \
        {lattice_key(columns(L1), 4)[1], lattice_key(columns(L2), 4)[1]}
    Ics, Scs = lattice_meet(F.L_PLUS, F.L_MINUS), lattice_sum(F.L_PLUS, F.L_MINUS)
    mcs = (index_in(F.L_PLUS, Ics) == 2 and index_in(F.L_MINUS, Ics) == 2 and contains(Ncs, Ics) and contains(Scs, Ncs)
           and index_in(Ncs, Ics) == 2)
    C2, F2, K2 = label_members(Ncs, acs, bcs)
    labcs = same_lattice(K2, Ics) and {lattice_key(columns(C2), 2)[1], lattice_key(columns(F2), 2)[1]} == \
        {lattice_key(columns(F.L_PLUS), 2)[1], lattice_key(columns(F.L_MINUS), 2)[1]}
    w = [1, 4, 7, 10]
    scale = mul(tr(Ncs), diag(w), Ncs) == scal(12, F.HCS(w))
    rows_vs_columns = same_lattice(F.B_PLUS, F.L_MINUS) and same_lattice(F.B_MINUS, F.L_PLUS)
    return record("L4.configurations", ["thm:hier(3)", "sec:l4"], m105 and lab105 and mcs and labcs and scale,
                  pencil_parent_is_third_lattice=m105, pencil_label_gives_members=lab105,
                  cs_parent_is_third_lattice=mcs, cs_label_gives_members=labcs, cs_gram_scale_equal=scale,
                  cs_columns_give_same_pair_swapped=rows_vs_columns)


def reflections(H=F.H, K=F.K):
    """fixed slopes and endpoint exchange of H, K, HKH and the wrong conjugate KHK"""
    info = {}
    for name, m in (("H", H), ("K", K), ("HKH", mul(H, K, H)), ("KHK", mul(K, H, K))):
        fp = rational_fixed_points(m)
        info[name] = {"fixed_inside": [str(x) for x in fp if F.positive(x)],
                      "exchanges_l_and_h": slope_map(m, F.L_END) == F.H_END and slope_map(m, F.H_END) == F.L_END}
    hk = mul(H, K)
    ok = (info["H"]["fixed_inside"] == ["-1"] and info["HKH"]["fixed_inside"] == ["7"]
          and info["K"]["fixed_inside"] == ["-13/5"] and info["KHK"]["fixed_inside"] == ["-181/69"]
          and all(v["exchanges_l_and_h"] for v in info.values())
          and hk[0][0] + hk[1][1] == 82 and det(hk) == 1)
    return record("L4.reflections", ["sec:l4", "thm:hier(3)"], ok, KHK_of_7=str(slope_map(mul(K, H, K), Fr(7))),
                  HK_trace=str(hk[0][0] + hk[1][1]), **info)


def slope_census(second="HKH"):
    """236 distinct slopes with 1 <= u <= 12, plus -181/69; the raw rule fails exactly at 7 + 1 of them"""
    sl = F.integral_slopes(12)
    pts = dict(sl)
    pts[Fr(-181, 69)] = (69, -181)
    fails, unreduced = [], []
    for r in sorted(pts):
        red, word = F.reduce_slope(r, second=second)
        if red is None:
            unreduced.append(str(r))
            continue
        if (r in F.EXITS) != (red in F.EXITS):
            fails.append({"slope": str(r), "point": list(pts[r]), "reduced": str(red), "word": word})
    ok = len(sl) == 236 and not unreduced and len(fails) == 8 and any(f["slope"] == "-181/69" for f in fails)
    return record("L4.slope_census", ["thm:hier(3)", "sec:l4"], ok, distinct_slopes_u_le_12=len(sl),
                  points=len(pts), raw_rule_failures=fails, not_reduced=unreduced[:10],
                  counts="distinct rational slopes v/u of integral positive points (u = v mod 2) with a "
                         "representative 1 <= u <= 12, plus the slope -181/69")


def controls():
    """negative controls: the wrong conjugate KHK and the unreduced slope -2"""
    wrong = slope_census(second="KHK")
    red, word = F.reduce_slope(Fr(-2))
    ok = (not wrong["passed"]) and len(wrong["detail"]["not_reduced"]) > 0 and red == 1 and word == ["H"] \
        and Fr(-2) not in F.EXITS and F.positive(Fr(-2))
    return record("L4.controls", ["thm:hier(3)", "sec:l4"], ok,
                  with_KHK_slopes_never_reduced=wrong["detail"]["not_reduced"],
                  r_minus_2={"point": [2, -4], "raw_rule_says": "not an exit (Level 4)", "reduced": str(red),
                             "word": word, "truth": "an exit (Level 1)"})


def eleven_points(eleven=F.ELEVEN):
    pts = []
    for u in range(1, 8):
        for v in range(-u - 1, 7 * u + 2):
            r = Fr(v, u)
            if (u - v) % 2 == 0 and -1 <= r <= 7:
                q = Fr(20 * u * u + 5 * u * v - v * v, 2)
                if q < 3 * u * u:
                    return record("L4.eleven_points", ["thm:min(3)", "thm:min(4)"], False, bound_violated=[u, v])
                if q <= 40:
                    pts.append((u, v, int(q)))
    off = sorted(p for p in pts if Fr(p[1], p[0]) not in F.EXITS)
    keep = True
    for r, (u, v) in F.integral_slopes(12).items():
        uu, vv = Fr(u), Fr(v)
        q0 = abs(20 * uu * uu + 5 * uu * vv - vv * vv)
        for _ in range(60):
            rr = vv / uu
            m = F.H if rr < -1 else F.HKH() if rr > 7 else None
            if m is None:
                break
            uu, vv = m[0][0] * uu + m[0][1] * vv, m[1][0] * uu + m[1][1] * vv
            keep &= uu.denominator == 1 and vv.denominator == 1 and (uu - vv) % 2 == 0 and uu > 0
        keep &= abs(20 * uu * uu + 5 * uu * vv - vv * vv) == q0
    ok = sorted(pts) == sorted(eleven) and off == [(2, 0, 40), (2, 12, 28)] and keep
    return record("L4.eleven_points", ["thm:min(3)", "thm:min(4)"], ok, points_u_v_sqrtdet=pts, off_exit=off,
                  reduction_keeps_integral_points_and_det=keep,
                  counts="integral points (u, v) with reduced slope in [-1, 7] and sqrt det <= 40")


def transport_784(W=F.W784):
    G105, Gcs = F.H105(2, 12), F.HCS([1, 4, 7, 28])
    rel = mul(tr(W), G105, W) == Gcs
    Wi = inv(W)
    av, bv = mul(Wi, col(F.A105)), mul(tr(W), col(F.B105))
    a_new = [int(x[0]) % 2 for x in av] if integral(av) else None
    b_new = [int(x[0]) % 2 for x in bv] if integral(bv) else None
    C1, F1, _ = label_members(eye(4), F.A105, F.B105)
    C2, F2, _ = label_members(eye(4), F.ACS, F.BCS)
    m1, m2 = mul(Wi, C1), mul(Wi, F1)
    members_ok = ((same_lattice(m1, C2) and same_lattice(m2, F2)) or (same_lattice(m1, F2) and same_lattice(m2, C2)))
    wrong = {"b as a vector": [int(x[0]) % 2 for x in mul(Wi, col(F.B105))] if integral(mul(Wi, col(F.B105))) else None,
             "a as a covector": [int(x[0]) % 2 for x in mul(tr(W), col(F.A105))],
             "a by W": [int(x[0]) % 2 for x in mul(W, col(F.A105))]}
    W0 = mul(inv(F.N), inv(F.D_COMMON), F.N_CS)
    common = (scal(Fr(1, 12), mul(tr(F.D_COMMON), diag(F.W_COMMON), F.D_COMMON)) == add(F.A, scal(6, F.X))
              and same_lattice(F.D_COMMON, F.L_PLUS) and same_lattice(mul(F.D_COMMON, F.R), F.L_MINUS))
    ok = (unimodular(W) and rel and a_new == F.ACS and b_new == F.BCS and members_ok and det(G105) == 784
          and all(v != F.ACS for v in wrong.values()) and common and W0 == W)
    return record("L4.transport_784", ["thm:min(4)"], ok, detW=str(det(W)), WtGW_equals_CS=rel,
                  label_transported=[a_new, b_new], wrong_rules=wrong, IndexTwo_common_point_D=common,
                  W_equals_Ninv_Dinv_Ncs=W0 == W)


def parent_1600(minimum_of_H0_half=None):
    divs = [d for d in range(1, 1601) if 1600 % d == 0]
    tuples = [k for k in itertools.combinations(divs, 4)
              if k[0] * k[1] * k[2] * k[3] == 1600 and len({x % 3 for x in k}) == 1]
    mins = {}
    for k in tuples:
        G = F.HCS(list(k))
        mins[str(k)] = str(minimum(G)) if integral(G) and det(G) == 1600 else "not integral"
    G0 = scal(Fr(1, 2), F.H0)
    m0 = minimum(G0) if minimum_of_H0_half is None else minimum_of_H0_half
    ok = (tuples == [(1, 4, 10, 40), (1, 4, 16, 25), (2, 5, 8, 20)] and [mins[str(k)] for k in tuples] == ["3", "3", "5"]
          and det(G0) == 1600 and m0 == 7 and F.H105(2, 0) == G0)
    return record("L4.parent_1600", ["thm:min(4)"], ok, cs_weights=[list(k) for k in tuples], cs_minima=mins,
                  H0_half_minimum=str(m0),
                  argument="a Conway-Sloane presentation is an isometry of the parent onto some H(k) with product "
                           "1600; the minimum is an isometry invariant")


def weights():
    least = {}
    for res in (0, 1, 2):
        c = [x for x in range(1, 40) if x % 3 == res]
        least[res] = min(a * b * cc * d for a, b, cc, d in itertools.combinations(c, 4))
    only280 = [k for k in itertools.combinations([d for d in range(1, 281) if 280 % d == 0], 4)
               if k[0] * k[1] * k[2] * k[3] == 280 and len({x % 3 for x in k}) == 1]
    integral_needs_congruence = integral(F.HCS([1, 4, 7, 10])) and not integral(F.HCS([1, 2, 4, 7]))
    signings, exchanges = {}, {}
    for pi in itertools.permutations(range(4)):
        sg = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if pi[i] > pi[j]:
                    sg = -sg
        found = []
        for e in itertools.product((1, -1), repeat=4):
            T = [[Fr(e[i]) if pi[i] == j else Fr(0) for j in range(4)] for i in range(4)]
            if mul(T, F.S0, tr(T)) == scal(sg, F.S0):
                found.append(T)
        signings["".join(map(str, pi))] = len(found)
        if found and sg == -1 and sum(1 for i in range(4) if pi[i] != i) == 2:
            exchanges["".join(map(str, pi))] = same_lattice(mul(found[0], F.L_PLUS), F.L_MINUS)
    ok = (least == {0: 1944, 1: 280, 2: 880} and only280 == [(1, 4, 7, 10)] and integral_needs_congruence
          and all(v > 0 for v in signings.values()) and len(exchanges) == 6 and all(exchanges.values()))
    return record("L4.weights", ["thm:hier(3)", "thm:min(3)", "cor:det"], ok,
                  least_product_by_residue_mod3={str(k): v for k, v in least.items()},
                  tuples_with_product_280=[list(k) for k in only280],
                  integral_needs_congruent_weights=integral_needs_congruence,
                  transposition_lifts_exchange_members=exchanges,
                  note="equal weights: the lift of their transposition preserves diag(w) and exchanges L+ and L-")


ALL = [normalization, period_maps, configurations, reflections, slope_census, controls, eleven_points, transport_784,
       parent_1600, weights]
