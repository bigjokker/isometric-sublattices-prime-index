"""Checks by complete enumeration of isometries (standard library, exact).

  exit_table        the five exits on [-1, 7]: all maps F -> C | preserving I | exchanges, and the unreduced images
  whole_interval    every slope of [-1, 7] at which the 105 members are isometric (one search over the interval)
  level4_points     no member isometry at the Level 4 points used in the paper; equal-weight controls are Level 1
  parents           Aut counts at 784 and 1600, the isometries between the two 784 parents, the labels of H0/2
  determinants      the template arithmetic of cor:det and its controls
  example           the five-minute example: an explicit exchange at the unreduced slope r = -2
"""
import itertools
from fractions import Fraction as Fr

from . import families as F
from .exact import (add, as_ints, bil, col, eye, gram, inv, isometries, label_image, label_members, lll, member_maps,
                    mul, qf, scal, short_vectors, tr, unimodular, det, integral, lattice_meet)
from .marked import record


def _counts(G, a, b):
    m, k, e = member_maps(G, a, b)
    return [len(m), len(k), len(e)]


def exit_table(table=F.EXIT_TABLE):
    got = {str(r): _counts(F.H105(1, int(r)), F.A105, F.B105) for r in F.EXITS}
    unred = {"-2 at (2,-4)": ((2, -4), Fr(1)), "-181/69 at (69,-181)": ((69, -181), Fr(-1)),
             "15/2 at (4,30)": ((4, 30), Fr(5)), "53/7 at (7,53)": ((7, 53), Fr(3))}
    gu = {k: _counts(F.H105(*p), F.A105, F.B105) for k, (p, r) in unred.items()}
    ok = all(got[str(r)] == list(table[r]) for r in table) and all(gu[k] == list(table[r]) for k, (p, r) in unred.items())
    return record("L4.exit_table", ["thm:hier(3)", "sec:l4"], ok, at_exits=got, unreduced_images=gu,
                  counts="isometries g of the ambient space with gF = C | those with gI = I | those also with gC = F")


def whole_interval(table=F.EXIT_TABLE, lo=Fr(-1), hi=Fr(7)):
    """members L1 = Z^4, L2 = R Z^4 with the metric A + r X: an isometry L2 -> L1 at slope r is an integral unimodular
    Y with Y^T M1(r) Y = M2(r), linear in r.  Columns lie in the union of two ellipsoids; each equation holds for all r,
    fixes r, or fails."""
    metric = lambda r: add(F.A, scal(r, F.X))
    B1, B2 = lll(eye(4), metric(Fr(3))), lll(F.R, metric(Fr(3)))
    I = lattice_meet(eye(4), F.R)
    M1lo, M1hi, M2lo, M2hi = gram(B1, metric(lo)), gram(B1, metric(hi)), gram(B2, metric(lo)), gram(B2, metric(hi))
    width = hi - lo

    def lin(a, b):
        P1 = scal(1 / width, add(b, scal(-1, a)))
        return add(a, scal(-lo, P1)), P1            # value at r = 0 and slope

    A1, X1 = lin(M1lo, M1hi)
    A2, X2 = lin(M2lo, M2hi)
    n = 4
    beta = [max(M2lo[i][i], M2hi[i][i]) for i in range(n)]
    cand = []
    for i in range(n):
        s = set()
        for G in (M1lo, M1hi):
            s.update(tuple(v) for v in short_vectors(G, beta[i]))
        keep = []
        for y in s:
            yv = [Fr(x) for x in y]
            c0, c1 = qf(A1, yv) - A2[i][i], qf(X1, yv) - X2[i][i]
            if c1 == 0:
                if c0 == 0:
                    keep.append((yv, None))
            elif lo <= -c0 / c1 <= hi:
                keep.append((yv, -c0 / c1))
        cand.append(keep)
    sols = []

    def bt(i, chosen, r):
        if i == n:
            sols.append(([c[:] for c in chosen], r))
            return
        for y, ry in cand[i]:
            rr = r
            if ry is not None:
                if rr is not None and rr != ry:
                    continue
                rr = ry
            ok = True
            for j in range(i):
                c0, c1 = bil(A1, chosen[j], y) - A2[j][i], bil(X1, chosen[j], y) - X2[j][i]
                if c1 == 0:
                    if c0 != 0:
                        ok = False
                        break
                else:
                    x = -c0 / c1
                    if not (lo <= x <= hi) or (rr is not None and rr != x):
                        ok = False
                        break
                    rr = x
            if ok:
                chosen.append(y)
                bt(i + 1, chosen, rr)
                chosen.pop()

    bt(0, [], None)
    by_r, whole = {}, 0
    B2i = inv(B2)
    for cols, r in sols:
        Y = tr(cols)
        if abs(det(Y)) != 1:
            continue
        if r is None:
            whole += 1
            continue
        g = mul(B1, Y, B2i)
        assert mul(tr(g), metric(r), g) == metric(r)
        c = by_r.setdefault(r, [0, 0, 0])
        c[0] += 1
        if unimodular(mul(inv(I), g, I)):
            c[1] += 1
            if unimodular(mul(inv(F.R), g)):
                c[2] += 1
    ok = whole == 0 and {k: tuple(v) for k, v in by_r.items()} == dict(table)
    return record("L4.whole_interval", ["thm:hier(3)", "sec:l4"], ok,
                  isometric_slopes={str(k): v for k, v in sorted(by_r.items())}, parameter_independent_maps=whole,
                  candidates_per_column=[len(c) for c in cand],
                  statement="on [-1, 7] the members are isometric exactly at the listed slopes")


def level4_points():
    p105 = {"(2,12) det 784": (2, 12), "(2,0) det 1600": (2, 0), "(3,17) det 5329": (3, 17),
            "(3,-5) det 1600": (3, -5)}
    cs = {"(1,4,7,10) det 280": [1, 4, 7, 10], "(1,4,7,28) det 784": [1, 4, 7, 28],
          "(1,7,13,19) det 1729": [1, 7, 13, 19]}
    eq = {"(1,4,4,7)": [1, 4, 4, 7], "(1,1,4,7)": [1, 1, 4, 7], "(2,5,5,8)": [2, 5, 5, 8]}
    g105 = {k: _counts(F.H105(*p), F.A105, F.B105) for k, p in p105.items()}
    gcs = {k: _counts(F.HCS(w), F.ACS, F.BCS) for k, w in cs.items()}
    geq = {k: _counts(F.HCS(w), F.ACS, F.BCS) for k, w in eq.items()}
    ok = all(v == [0, 0, 0] for v in g105.values()) and all(v == [0, 0, 0] for v in gcs.values()) and \
        all(v[2] > 0 for v in geq.values())
    return record("L4.level4_points", ["thm:hier(3)", "thm:min(3)", "thm:min(4)", "cor:det"], ok,
                  pencil_points=g105, conway_sloane_distinct=gcs, conway_sloane_equal_weights=geq,
                  counts="isometries F -> C | preserving I | exchanges; zero means the members are not isometric")


def parents():
    G105, Gcs = F.H105(2, 12), F.HCS([1, 4, 7, 28])
    aut = isometries(eye(4), eye(4), G105)
    gs = [mul(h, F.W784) for h in aut]
    carry = [label_image(inv(g), F.A105, F.B105) == (F.ACS, F.BCS) for g in gs]
    G0 = scal(Fr(1, 2), F.H0)
    aut0 = isometries(eye(4), eye(4), G0)
    hits = [g for g in aut0 if label_image(g, F.A105, F.B105) == ([0, 1, 1, 0], [1, 1, 1, 0])]
    labels = []
    for ai in range(1, 16):
        for bi in range(1, 16):
            av = [(ai >> (3 - k)) & 1 for k in range(4)]
            bv = [(bi >> (3 - k)) & 1 for k in range(4)]
            if sum(x * y for x, y in zip(av, bv)) % 2 == 0:
                labels.append((av, bv))
    equal = []
    for av, bv in labels:
        C, Fm, _ = label_members(eye(4), av, bv)
        if _theta(C, G0, 40) == _theta(Fm, G0, 40):
            equal.append("".join(map(str, av)) + "/" + "".join(map(str, bv)))
    ok = (len(aut) == 2 and all(mul(tr(g), G105, g) == Gcs for g in gs) and all(carry) and len(aut0) == 4
          and len(hits) == 2 and len(labels) == 105 and sorted(equal) == ["0010/0100", "0110/1110"])
    return record("L4.parents", ["thm:min(4)"], ok, aut_784_pencil_parent=len(aut), isometries_784_parents=len(gs),
                  all_carry_label=all(carry), aut_H0_half=len(aut0), carrying_0010_0100_to_0110_1110=len(hits),
                  labels_with_equal_member_theta_through_norm_40=equal)


def _theta(B, G, nmax):
    Gb = gram(lll(B, G), G)
    cnt = {}
    for v in short_vectors(Gb, nmax):
        q = str(qf(Gb, [Fr(y) for y in v]))
        cnt[q] = cnt.get(q, 0) + 1
    return cnt


def _omega(n):
    c, p = 0, 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            c += 1
        p += 1
    return c + (1 if n > 1 else 0)


def determinants(bound=3000):
    sq = True
    for u in range(1, 40):
        for v in range(-3 * u, 8 * u + 1):
            if (u - v) % 2 == 0 and F.positive(Fr(v, u)):
                q = 20 * u * u + 5 * u * v - v * v
                sq &= q % 2 == 0 and F.det105(u, v) == (q // 2) ** 2
    rows = []
    for res in (0, 1, 2):
        cands = [x for x in range(1, bound + 1) if x % 3 == res]

        def gen(start, depth, prod, acc):
            if depth == 4:
                rows.append(tuple(acc))
                return
            for x in cands:
                if x <= start:
                    continue
                if prod * x ** (4 - depth) > bound:
                    break
                gen(x, depth + 1, prod * x, acc + [x])

        gen(0, 0, 1, [])
    prods = sorted({(k[0] * k[1] * k[2] * k[3], k) for k in rows})
    small = [p for p, k in prods if _omega(p) <= 2]
    three = [(p, list(k)) for p, k in prods if _omega(p) == 3]
    even_ok = True
    for p, k in prods:
        G = F.HCS(list(k))
        if all(G[i][i] % 2 == 0 for i in range(4)):
            even_ok &= all(x % 2 == 0 for x in k) and p % 16 == 0
    for u in range(1, 40):
        for v in range(-3 * u, 8 * u + 1):
            if (u - v) % 2 == 0 and F.positive(Fr(v, u)):
                G = F.H105(u, v)
                even_ok &= G[1][1] == 4 * u + v
                if all(G[i][i] % 2 == 0 for i in range(4)):
                    even_ok &= u % 2 == 0 and v % 2 == 0 and det(G) % 2 == 0
    ok = (sq and not small and three and three[0] == (1729, [1, 7, 13, 19]) and all(p != 5329 for p, k in prods)
          and even_ok and F.det105(3, 17) == 5329 and det(F.HCS([1, 7, 13, 19])) == 1729)
    return record("L4.determinants", ["cor:det"], ok, pencil_det_is_square=sq,
                  cs_products_with_at_most_two_prime_factors=small, cs_products_with_three_prime_factors=three[:5],
                  even_template_parents_have_even_det=even_ok,
                  scope="Conway-Sloane weight tuples with product <= %d; pencil points with u < 40" % bound)


def example():
    """the five-minute example: (u, v) = (2, -4), slope -2 = H(1), not one of the five printed exits"""
    G = F.H105(2, -4)
    a, b = F.A105, F.B105
    maps, keep, exch = member_maps(G, a, b)
    g = sorted(exch, key=lambda x: sum(abs(y) for r in x for y in r))[0] if exch else None
    detail = {"G": as_ints(G), "det": str(det(G)), "a": a, "b": b}
    ok = False
    if g is not None:
        gi = as_ints(g)
        ga = [sum(gi[i][j] * a[j] for j in range(4)) for i in range(4)]
        w = [Fr(x - y, 2) for x, y in zip(ga, a)]
        bg = [sum(b[i] * gi[i][j] for i in range(4)) % 2 for j in range(4)]
        red = mul(F.H, col([2, -4]))
        detail.update(g=gi, gTGg_is_G=mul(tr(g), G, g) == G, b_g_mod2=bg, half_ga_minus_a=[str(x) for x in w],
                      H_of_2_minus4=[str(red[0][0]), str(red[1][0])])
        ok = (mul(tr(g), G, g) == G and integral(g) and bg == b and all(x.denominator == 1 for x in w)
              and sum(b[i] * int(w[i]) for i in range(4)) % 2 == 1 and [red[0][0], red[1][0]] == [1, 1])
    return record("L4.example", ["thm:hier(3)", "sec:l4"], ok, **detail,
                  how_to_check="1) g^T G g = G; 2) b g = b mod 2, so g keeps I = ker b; 3) w = (g a - a)/2 is "
                               "integral with b.w odd, so g(a/2) lies in F; hence g exchanges C and F (Level 1), "
                               "although -2 is not one of -1, 1, 3, 5, 7; H maps (2, -4) to (1, 1)")


ALL = [exit_table, whole_interval, level4_points, parents, determinants, example]
