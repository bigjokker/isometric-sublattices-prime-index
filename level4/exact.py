"""Exact linear algebra and lattice tools for the Level 4 checks (standard library only).

Matrices are lists of rows of fractions.Fraction.  A lattice of full rank in Q^n is given by a basis matrix whose
COLUMNS are the basis vectors.  Everything is exact; no floating point is used in any decision.
"""
import math
from fractions import Fraction as Fr

# ------------------------------------------------------------------------------------------------ matrices


def mat(rows, scale=1):
    return [[Fr(x) * Fr(scale) for x in r] for r in rows]


def tr(a):
    return [list(r) for r in zip(*a)]


def mul(*ms):
    out = ms[0]
    for b in ms[1:]:
        out = [[sum(out[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(out))]
    return out


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scal(c, a):
    return [[Fr(c) * x for x in r] for r in a]


def eye(n):
    return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]


def diag(v):
    return [[Fr(v[i]) if i == j else Fr(0) for j in range(len(v))] for i in range(len(v))]


def det(a):
    a = [r[:] for r in a]
    n, d = len(a), Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if a[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            a[c], a[p] = a[p], a[c]
            d = -d
        d *= a[c][c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            if f:
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return d


def inv(a):
    n = len(a)
    m = [r[:] + e for r, e in zip(a, eye(n))]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(n):
            if r != c and m[r][c]:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [r[n:] for r in m]


def integral(a):
    return all(Fr(x).denominator == 1 for r in a for x in r)


def unimodular(a):
    return integral(a) and abs(det(a)) == 1


def qf(G, x):
    n = len(x)
    return sum(G[i][j] * x[i] * x[j] for i in range(n) for j in range(n))


def bil(G, x, y):
    n = len(x)
    return sum(G[i][j] * x[i] * y[j] for i in range(n) for j in range(n))


def gram(B, G):
    return mul(tr(B), G, B)


def col(v):
    return [[Fr(x)] for x in v]


def as_ints(a):
    return [[int(x) for x in r] for r in a]


def as_text(a):
    return [[str(x) for x in r] for r in a]


# ------------------------------------------------------------------------------------------------ lattices


def columns(a):
    return [list(c) for c in zip(*a)]


def hnf_rows(vecs, n):
    """canonical echelon basis (Hermite normal form, positive pivots, reduced above) of the Z-span of integer rows"""
    rows = [list(v) for v in vecs if any(v)]
    basis = []
    for c in range(n):
        piv = [r for r in rows if r[c] != 0]
        rest = [r for r in rows if r[c] == 0]
        while len(piv) > 1:
            piv.sort(key=lambda r: abs(r[c]))
            p, new = piv[0], [piv[0]]
            for r in piv[1:]:
                q = r[c] // p[c]
                r2 = [x - q * y for x, y in zip(r, p)]
                if r2[c] != 0:
                    new.append(r2)
                elif any(r2):
                    rest.append(r2)
            piv = new
        if piv:
            p = piv[0]
            basis.append([-x for x in p] if p[c] < 0 else p)
        rows = rest
    assert not any(any(r) for r in rows)
    pc = [next(c for c in range(n) if b[c]) for b in basis]
    for i in range(len(basis)):
        for j in range(i):
            q = basis[j][pc[i]] // basis[i][pc[i]]
            if q:
                basis[j] = [x - q * y for x, y in zip(basis[j], basis[i])]
    return basis


def _lcm_den(vectors):
    D = 1
    for v in vectors:
        for x in v:
            d = Fr(x).denominator
            D = D * d // math.gcd(D, d)
    return D


def lattice_key(gens, D=None):
    """(D, canonical key) of the Z-span of rational column vectors 'gens', after scaling by D"""
    if D is None:
        D = _lcm_den(gens)
    vecs = [[int(Fr(x) * D) for x in v] for v in gens]
    assert all(Fr(x) * D == y for v, w in zip(gens, vecs) for x, y in zip(v, w))
    return D, tuple(tuple(r) for r in hnf_rows(vecs, len(gens[0])))


def same_lattice(B1, B2):
    g1, g2 = columns(B1), columns(B2)
    D = _lcm_den(g1 + g2)
    return lattice_key(g1, D)[1] == lattice_key(g2, D)[1]


def span_basis(gens):
    D, key = lattice_key(gens)
    assert len(key) == len(gens[0]), "generators do not span a full lattice"
    return tr([[Fr(x, D) for x in r] for r in key])


def lattice_sum(B1, B2):
    return span_basis(columns(B1) + columns(B2))


def lattice_meet(B1, B2):
    """intersection, as the dual of the sum of the duals (standard dot product)"""
    return tr(inv(lattice_sum(tr(inv(B1)), tr(inv(B2)))))


def index_in(Bbig, Bsmall):
    return abs(det(Bsmall) / det(Bbig))


def contains(Bbig, Bsmall):
    return integral(mul(inv(Bbig), Bsmall))


def label_members(N, a, b):
    """members C, F and kernel I (bases, columns) of the label (a, b) on the parent with column basis N:
    I = {y : b.y even}, C = I + Z a/2, F = I + Z (a/2 + t) with b.t odd; returned in the coordinates of N's space"""
    n = len(a)
    ones = [i for i in range(n) if b[i] % 2]
    assert ones, "b must be nonzero mod 2"
    gens = []
    for i in range(n):
        e = [Fr(0)] * n
        e[i] = Fr(2) if i in ones else Fr(1)
        gens.append(e)
    for i in ones[1:]:
        e = [Fr(0)] * n
        e[ones[0]] = Fr(1)
        e[i] = Fr(1)
        gens.append(e)
    K = span_basis(gens)
    t = [Fr(int(i == ones[0])) for i in range(n)]
    ah = [Fr(x, 2) for x in a]
    C = span_basis(columns(K) + [ah])
    F = span_basis(columns(K) + [[x + y for x, y in zip(ah, t)]])
    return mul(N, C), mul(N, F), mul(N, K)


def label_image(g, a, b):
    """image of the label (a, b) under a change of coordinates x' = g x of the parent: a -> g a, b -> g^-T b (mod 2)"""
    av = mul(g, col(a))
    bv = mul(tr(inv(g)), col(b))
    assert integral(av) and integral(bv), "g is not integral on the parent"
    return [int(x[0]) % 2 for x in av], [int(x[0]) % 2 for x in bv]


# ------------------------------------------------------------------------------------------------ reduction, enumeration


def lll(B, G, delta=Fr(3, 4)):
    """LLL-reduced basis (columns) of the lattice with basis B, for the positive definite Gram G"""
    b = columns(B)
    n = len(b)

    def gso():
        bs, mu, Bn = [], [[Fr(0)] * n for _ in range(n)], []
        for i in range(n):
            v = b[i][:]
            for j in range(i):
                mu[i][j] = bil(G, b[i], bs[j]) / Bn[j]
                v = [x - mu[i][j] * y for x, y in zip(v, bs[j])]
            bs.append(v)
            Bn.append(bil(G, v, v))
        return mu, Bn

    mu, Bn = gso()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                b[k] = [x - q * y for x, y in zip(b[k], b[j])]
                mu, Bn = gso()
        if Bn[k] >= (delta - mu[k][k - 1] ** 2) * Bn[k - 1]:
            k += 1
        else:
            b[k], b[k - 1] = b[k - 1], b[k]
            mu, Bn = gso()
            k = max(k - 1, 1)
    out = tr(b)
    assert unimodular(mul(inv(B), out)), "reduction changed the lattice"
    return out


def short_vectors(G, bound):
    """all nonzero integer x with G[x] <= bound (Fincke-Pohst with exact arithmetic)"""
    n = len(G)
    q = [r[:] for r in G]
    for i in range(n):
        for j in range(i + 1, n):
            q[j][i] = q[i][j]
            q[i][j] = q[i][j] / q[i][i]
        for k in range(i + 1, n):
            for l in range(k, n):
                q[k][l] = q[k][l] - q[k][i] * q[i][l]
    out = []
    x = [0] * n

    def rec(i, rem):
        c = sum(q[i][j] * x[j] for j in range(i + 1, n))
        bnd = rem / q[i][i]
        s = math.isqrt(math.floor(bnd)) + 1
        for k in range(math.floor(-c) - s, math.ceil(-c) + s + 1):
            t = (k + c) ** 2
            if t <= bnd:
                x[i] = k
                if i == 0:
                    if any(x):
                        out.append(x[:])
                else:
                    rec(i - 1, rem - q[i][i] * t)
        x[i] = 0

    rec(n - 1, Fr(bound))
    return out


def minimum(G):
    """minimum of a positive definite Gram, by complete enumeration below the least diagonal entry"""
    B = min(G[i][i] for i in range(len(G)))
    return min(qf(G, [Fr(y) for y in v]) for v in short_vectors(G, B))


def isometries(Bsrc, Bdst, G):
    """all linear g with g^T G g = G and g(span Bsrc) = span Bdst (complete; images of a reduced basis)"""
    S2, T2 = lll(Bsrc, G), lll(Bdst, G)
    GS, GT = gram(S2, G), gram(T2, G)
    n = len(GS)
    if det(GS) != det(GT):
        return []
    need = max(GS[i][i] for i in range(n))
    by_norm = {}
    for v in short_vectors(GT, need):
        fv = [Fr(y) for y in v]
        by_norm.setdefault(qf(GT, fv), []).append(fv)
    cand = [by_norm.get(GS[i][i], []) for i in range(n)]
    cache = {}

    def gv(y):
        k = tuple(y)
        if k not in cache:
            cache[k] = [sum(GT[i][j] * y[j] for j in range(n)) for i in range(n)]
        return cache[k]

    sols = []

    def bt(i, chosen):
        if i == n:
            sols.append([c[:] for c in chosen])
            return
        for y in cand[i]:
            g = gv(y)
            if all(sum(a * b for a, b in zip(chosen[j], g)) == GS[j][i] for j in range(i)):
                chosen.append(y)
                bt(i + 1, chosen)
                chosen.pop()

    bt(0, [])
    out = []
    S2i = inv(S2)
    for cols in sols:
        Y = tr(cols)
        if abs(det(Y)) != 1:
            continue
        g = mul(T2, Y, S2i)
        assert mul(tr(g), G, g) == G
        out.append(g)
    return out


def isometries_between(G1, G2):
    """all integral X with X^T G2 X = G1 (lattices Z^n with Grams G1 and G2; x2 = X x1); complete"""
    n = len(G1)
    B1, B2 = lll(eye(n), G1), lll(eye(n), G2)
    GS, GT = gram(B1, G1), gram(B2, G2)
    if det(GS) != det(GT):
        return []
    need = max(GS[i][i] for i in range(n))
    by_norm = {}
    for v in short_vectors(GT, need):
        fv = [Fr(y) for y in v]
        by_norm.setdefault(qf(GT, fv), []).append(fv)
    cand = [by_norm.get(GS[i][i], []) for i in range(n)]
    sols = []

    def bt(i, chosen):
        if i == n:
            sols.append([c[:] for c in chosen])
            return
        for y in cand[i]:
            if all(bil(GT, chosen[j], y) == GS[j][i] for j in range(i)):
                chosen.append(y)
                bt(i + 1, chosen)
                chosen.pop()

    bt(0, [])
    out = []
    B1i = inv(B1)
    for cols in sols:
        Y = tr(cols)
        if abs(det(Y)) != 1:
            continue
        Xm = mul(B2, Y, B1i)
        assert mul(tr(Xm), G2, Xm) == G1 and unimodular(Xm)
        out.append(Xm)
    return out


def member_maps(G, a, b):
    """(all isometries F -> C, those preserving I, exchanges among these) for the label (a, b) on the Gram G"""
    C, F, I = label_members(eye(len(a)), a, b)
    maps = isometries(F, C, G)
    keep = [g for g in maps if unimodular(mul(inv(I), g, I))]
    exch = [g for g in keep if unimodular(mul(inv(F), g, C))]
    return maps, keep, exch


# ------------------------------------------------------------------------------------------------ Q(sqrt 105)


class Q105:
    """numbers a + b sqrt(105) with rational a, b"""
    D = 105

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o):
        o = o if isinstance(o, Q105) else Q105(o)
        return Q105(s.a + o.a, s.b + o.b)

    def __mul__(s, o):
        o = o if isinstance(o, Q105) else Q105(o)
        return Q105(s.a * o.a + Q105.D * s.b * o.b, s.a * o.b + s.b * o.a)

    def inverse(s):
        n = s.a * s.a - Q105.D * s.b * s.b
        return Q105(s.a / n, -s.b / n)

    def __eq__(s, o):
        o = o if isinstance(o, Q105) else Q105(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))

    def __repr__(s):
        return "%s%+s*sqrt105" % (s.a, s.b)


def slope_map(m, r):
    """action of the 2x2 matrix m on the slope r = v/u of the column (u, v)"""
    if isinstance(r, Q105):
        return (Q105(m[1][0]) + r * Q105(m[1][1])) * (Q105(m[0][0]) + r * Q105(m[0][1])).inverse()
    return (m[1][0] + m[1][1] * r) / (m[0][0] + m[0][1] * r)


def rational_fixed_points(m):
    """the fixed slopes of m when they are rational (roots of m01 r^2 + (m00 - m11) r - m10)"""
    A, B, C = m[0][1], m[0][0] - m[1][1], -m[1][0]
    disc = B * B - 4 * A * C
    num, den = disc.numerator, disc.denominator
    s = math.isqrt(num * den)
    if s * s != num * den:
        raise ValueError("irrational fixed points")
    sq = Fr(s, den)
    return sorted([(-B - sq) / (2 * A), (-B + sq) / (2 * A)])
