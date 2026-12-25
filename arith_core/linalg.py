"""Exact rational and integer linear algebra, HNF, LLL, Fincke-Pohst, and complete isometries.

Conventions: vectors are sequences of ints or Fractions; basis matrices store basis vectors as COLUMNS.
Standard library only; assertions required. Derived from the prior internal arithmetic engine (MIT license).
"""
from fractions import Fraction as Fr
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def mmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def tr(A):
    return [list(r) for r in zip(*A)]


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def det(A):
    n = len(A)
    M = [[Fr(x) for x in r] for r in A]
    d = Fr(1)
    for i in range(n):
        p = next((k for k in range(i, n) if M[k][i] != 0), None)
        if p is None:
            return Fr(0)
        if p != i:
            M[i], M[p] = M[p], M[i]
            d = -d
        d *= M[i][i]
        for k in range(i + 1, n):
            f = M[k][i] / M[i][i]
            if f:
                for j in range(i, n):
                    M[k][j] -= f * M[i][j]
    return d


def inv(A):
    n = len(A)
    M = [[Fr(x) for x in r] + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for i in range(n):
        p = next(k for k in range(i, n) if M[k][i] != 0)
        M[i], M[p] = M[p], M[i]
        piv = M[i][i]
        M[i] = [x / piv for x in M[i]]
        for k in range(n):
            if k != i and M[k][i]:
                f = M[k][i]
                M[k] = [x - f * y for x, y in zip(M[k], M[i])]
    return [r[n:] for r in M]


def col(A, j):
    return [A[i][j] for i in range(len(A))]


def from_cols(cols):
    return [list(r) for r in zip(*cols)]


def gram(Bas, G):
    """Gram matrix of the columns of Bas under ambient Gram G."""
    return mmul(mmul(tr(Bas), G), Bas)


def is_int_mat(A):
    return all(Fr(x).denominator == 1 for r in A for x in r)


def to_int(A):
    assert is_int_mat(A)
    return [[int(Fr(x)) for x in r] for r in A]


def content(G):
    """Positive gcd of the entries of a rational Gram matrix (as a Fraction)."""
    den = 1
    for r in G:
        for x in r:
            x = Fr(x)
            den = den * x.denominator // gcd(den, x.denominator)
    g = 0
    for r in G:
        for x in r:
            g = gcd(g, int(Fr(x) * den))
    return Fr(g, den)


def integral_scaled(G):
    """Scale a rational Gram matrix to a primitive integral Gram matrix."""
    c = content(G)
    return to_int([[Fr(x) / c for x in r] for r in G]), c


def hnf_basis(gens):
    """Hermite normal form basis (list of row vectors) of the Z-span of full-rank integer vectors."""
    rows = [list(map(int, g)) for g in gens if any(g)]
    n = len(rows[0])
    out = []
    for c in range(n):
        piv = None
        rest = []
        for r in rows:
            if r[c] == 0:
                rest.append(r)
                continue
            if piv is None:
                piv = r
                continue
            a, b = piv, r
            while b[c] != 0:
                q = a[c] // b[c]
                a = [x - q * y for x, y in zip(a, b)]
                a, b = b, a
            piv = a
            if any(b):
                rest.append(b)
        if piv is None:
            raise ValueError("generators are not full rank")
        if piv[c] < 0:
            piv = [-x for x in piv]
        out.append(piv)
        rows = rest
    assert not any(any(r) for r in rows)
    for i in range(n):
        for k in range(i):
            q = out[k][i] // out[i][i]
            out[k] = [x - q * y for x, y in zip(out[k], out[i])]
    return out


def lattice_cols(gens):
    """Column basis matrix of the Z-span of integer generator vectors."""
    return from_cols(hnf_basis(gens))


def coords(Bas, v):
    return [sum(r[k] * v[k] for k in range(len(v))) for r in inv(Bas)]


def member(Bas, v, Binv=None):
    Binv = Binv if Binv is not None else inv(Bas)
    return all(Fr(sum(r[k] * v[k] for k in range(len(v)))).denominator == 1 for r in Binv)


def same_lattice(B1, B2):
    i1, i2 = inv(B1), inv(B2)
    return (all(member(B2, col(B1, j), i2) for j in range(len(B1)))
            and all(member(B1, col(B2, j), i1) for j in range(len(B2))))


def contained(B1, B2):
    """Return True iff lattice(B1) is a subset of lattice(B2)."""
    i2 = inv(B2)
    return all(member(B2, col(B1, j), i2) for j in range(len(B1)))


def index_in(Bsub, Bsup):
    assert contained(Bsub, Bsup)
    return abs(det(Bsub) / det(Bsup))


def apply(g, Bas):
    return mmul(g, Bas)


def lll_gram(A, delta=Fr(3, 4)):
    """Exact Gram LLL. Returns (U, A') with A' = U^t A U and U unimodular integer."""
    n = len(A)
    A = [[Fr(x) for x in r] for r in A]
    U = ident(n)

    def gso(mat):
        mu = [[Fr(0)] * n for _ in range(n)]
        bs = [Fr(0)] * n
        for i in range(n):
            for j in range(i):
                mu[i][j] = (mat[i][j] - sum(mu[j][k] * mu[i][k] * bs[k] for k in range(j))) / bs[j]
            bs[i] = mat[i][i] - sum(mu[i][k] ** 2 * bs[k] for k in range(i))
        return mu, bs

    def swap(mat, uni, i, j):
        for r in mat:
            r[i], r[j] = r[j], r[i]
        mat[i], mat[j] = mat[j], mat[i]
        for r in uni:
            r[i], r[j] = r[j], r[i]

    def addmul(mat, uni, i, j, q):
        for r in uni:
            r[i] -= q * r[j]
        for r in range(n):
            mat[r][i] -= q * mat[r][j]
        for c in range(n):
            mat[i][c] -= q * mat[j][c]

    k = 1
    while k < n:
        mu, bs = gso(A)
        for j in range(k - 1, -1, -1):
            mu, bs = gso(A)
            q = round(mu[k][j])
            if q:
                addmul(A, U, k, j, q)
        mu, bs = gso(A)
        if bs[k] >= (delta - mu[k][k - 1] ** 2) * bs[k - 1]:
            k += 1
        else:
            swap(A, U, k, k - 1)
            k = max(k - 1, 1)
    return U, A


def ldl(A):
    n = len(A)
    q = [[Fr(x) for x in r] for r in A]
    for i in range(n):
        assert q[i][i] > 0, "Gram matrix is not positive definite"
        for j in range(i + 1, n):
            q[j][i] = q[i][j]
            q[i][j] = q[i][j] / q[i][i]
        for k in range(i + 1, n):
            for l in range(k, n):
                q[k][l] -= q[k][i] * q[i][l]
    return q


def _exact_interval(center, rad_sq):
    """Exact integer bounds [lo, hi] containing every integer v with (v - center)^2 <= rad_sq."""
    if rad_sq < 0:
        return 1, 0
    r = Fr(rad_sq)
    c = Fr(center)
    a, b = c.numerator, c.denominator
    u = isqrt(r.numerator * b * b // r.denominator)
    # (b*v - a)^2 <= r.num * b^2 / r.den  =>  |b*v - a| <= u (with exact floor, add +-1 margin)
    lo = (a - u) // b - 1
    hi = (a + u) // b + 1
    return lo, hi


def short_vectors(A, bound):
    """All nonzero integer x with x^t A x <= bound (A positive definite rational). Uses exact isqrt."""
    n = len(A)
    q = ldl(A)
    bound = Fr(bound)
    x = [0] * n
    out = []

    def rec(i, rem):
        c = -sum(q[i][j] * x[j] for j in range(i + 1, n))
        lo, hi = _exact_interval(c, rem / q[i][i])
        for v in range(lo, hi + 1):
            t = q[i][i] * (v - c) ** 2
            if t <= rem:
                x[i] = v
                if i == 0:
                    out.append(tuple(x))
                else:
                    rec(i - 1, rem - t)
        x[i] = 0

    rec(n - 1, bound)
    res = []
    for v in out:
        if any(v):
            nv = sum(A[i][j] * v[i] * v[j] for i in range(n) for j in range(n))
            assert nv <= bound
            res.append((v, nv))
    return res


def isometries(A, B, limit=None):
    """All integer X (columns = images of basis of A in coords of B) with X^t B X = A."""
    n = len(A)
    assert det(A) == det(B) and det(A) > 0
    bound = max(A[i][i] for i in range(n))
    vecs = short_vectors(B, bound)
    cand = [[v for v, nv in vecs if nv == A[j][j]] for j in range(n)]
    Bv = {v: tuple(sum(B[i][k] * v[k] for k in range(n)) for i in range(n)) for v, _ in vecs}
    sols = []
    chosen = []

    def rec(j):
        if limit is not None and len(sols) >= limit:
            return
        if j == n:
            sols.append(from_cols([list(c) for c in chosen]))
            return
        for v in cand[j]:
            bv = Bv[v]
            ok = True
            for i, w in enumerate(chosen):
                if sum(w[k] * bv[k] for k in range(n)) != A[i][j]:
                    ok = False
                    break
            if ok:
                chosen.append(v)
                rec(j + 1)
                chosen.pop()

    rec(0)
    for X in sols:
        assert gram(X, B) == [[Fr(x) for x in r] for r in A] or gram(X, B) == A
        assert abs(det(X)) == 1
    return sols, {"candidates_per_column": [len(c) for c in cand], "vectors_up_to_max_norm": len(vecs)}


def reduced(Bas, G):
    """LLL-reduce lattice(Bas) under G; return (basis cols in ambient coords, primitive integral Gram, scale)."""
    A = gram(Bas, G)
    Ai, c = integral_scaled(A)
    U, _ = lll_gram(Ai)
    Bn = mmul(Bas, U)
    An, c2 = integral_scaled(gram(Bn, G))
    assert c2 == c
    return Bn, An, c


def all_isometries_between(B1, B2, G):
    """All rational ambient maps g with g(lattice B1) = lattice B2 and g^t G g = G."""
    R1, A1, c1 = reduced(B1, G)
    R2, A2, c2 = reduced(B2, G)
    if c1 != c2 or det(A1) != det(A2):
        return [], {"reason": "content or determinant differ", "c": [str(c1), str(c2)]}
    Xs, st = isometries(A1, A2)
    gs = []
    R1i = inv(R1)
    for X in Xs:
        g = mmul(mmul(R2, X), R1i)
        assert gram(g, G) == [[Fr(x) for x in r] for r in G]
        gs.append(g)
    return gs, st


def automorphisms(Bas, G):
    return all_isometries_between(Bas, Bas, G)


def matkey(g):
    return tuple(tuple(str(Fr(x)) for x in r) for r in g)
