"""Exact number-field arithmetic, Pohst-Zassenhaus round-2 maximal orders, and maximal submodules.

Elements of k = Q[x]/(f) are lists of Fractions in the power basis 1, beta, ...
Orders and ideals are column-basis matrices in power coordinates.
Derived from the prior internal arithmetic engine (MIT license).
"""
from fractions import Fraction as Fr
from math import gcd
import itertools
from . import linalg as L

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def polymul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


class Field:
    """Number field k = Q[x]/(f), with f monic and coefficients ordered low-to-high."""

    def __init__(self, f):
        self.f = [Fr(c) for c in f]
        assert self.f[-1] == 1
        self.n = len(f) - 1
        n = self.n
        self.comp = [[Fr(0)] * n for _ in range(n)]
        for i in range(n - 1):
            self.comp[i + 1][i] = Fr(1)
        for r in range(n):
            self.comp[r][n - 1] = -self.f[r]
        self.one = [Fr(1)] + [Fr(0)] * (n - 1)
        self.beta = [Fr(0)] * n
        if n == 1:
            self.beta = [-self.f[0]]
        else:
            self.beta[1] = Fr(1)
        binv = self.inverse(self.beta)
        self.betap = [4 * c for c in binv]
        self.conj_mat = L.from_cols([self.pow(self.betap, i) for i in range(n)])

    def mulmat(self, x):
        n = self.n
        cols = []
        v = list(x)
        for _ in range(n):
            cols.append(v)
            v = [sum(self.comp[r][c] * v[c] for c in range(n)) for r in range(n)]
        return L.from_cols(cols)

    def mul(self, x, y):
        M = self.mulmat(x)
        return [sum(M[r][c] * y[c] for c in range(self.n)) for r in range(self.n)]

    def pow(self, x, e):
        r = list(self.one)
        for _ in range(e):
            r = self.mul(r, x)
        return r

    def inverse(self, x):
        Mi = L.inv(self.mulmat(x))
        return [Mi[r][0] for r in range(self.n)]

    def conj(self, x):
        return [sum(self.conj_mat[r][c] * x[c] for c in range(self.n)) for r in range(self.n)]

    def trace(self, x):
        M = self.mulmat(x)
        return sum(M[i][i] for i in range(self.n))

    def norm(self, x):
        return L.det(self.mulmat(x))

    def charpoly(self, x):
        return charpoly(self.mulmat(x))


def charpoly(M):
    """Exact Faddeev-LeVerrier characteristic polynomial (low-to-high monic coefficients)."""
    n = len(M)
    M = [[Fr(v) for v in r] for r in M]
    c = [Fr(0)] * (n + 1)
    c[n] = Fr(1)
    Mk = [[Fr(0)] * n for _ in range(n)]
    eye = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        Mk = L.mmul(M, [[Mk[i][j] + c[n - k + 1] * eye[i][j] for j in range(n)] for i in range(n)])
        c[n - k] = -sum(Mk[i][i] for i in range(n)) / k
    return c


def is_integral_element(F, x):
    return all(Fr(c).denominator == 1 for c in F.charpoly(x))


def span_basis(vectors, n):
    """Column Z-basis of the span of full-rank rational vectors of length n."""
    den = 1
    for v in vectors:
        for c in v:
            den = den * Fr(c).denominator // gcd(den, Fr(c).denominator)
    ints = [[int(Fr(c) * den) for c in v] for v in vectors]
    rows = L.hnf_basis(ints)
    return L.from_cols([[Fr(c, den) for c in r] for r in rows])


def basis_cols(B):
    return [L.col(B, j) for j in range(len(B[0]))]


def disc_of(F, B):
    cols = basis_cols(B)
    return L.det([[F.trace(F.mul(a, b)) for b in cols] for a in cols])


def coords_in(B, Binv, x):
    return [sum(Binv[r][c] * x[c] for c in range(len(x))) for r in range(len(Binv))]


def is_ring(F, B):
    cols = basis_cols(B)
    Bi = L.inv(B)
    if any(Fr(c).denominator != 1 for c in coords_in(B, Bi, F.one)):
        return False
    for a in cols:
        for b in cols:
            if any(Fr(c).denominator != 1 for c in coords_in(B, Bi, F.mul(a, b))):
                return False
    return True


def kernel_mod_p(A, p):
    """Basis of {x in F_p^m : A x = 0}, A a list of integer rows."""
    rows = [[c % p for c in r] for r in A]
    m = len(A[0]) if A else 0
    piv_cols = []
    R = []
    for r in rows:
        r = list(r)
        for pc, pr in zip(piv_cols, R):
            if r[pc]:
                f = r[pc]
                r = [(x - f * y) % p for x, y in zip(r, pr)]
        lead = next((j for j in range(m) if r[j]), None)
        if lead is None:
            continue
        invl = pow(r[lead], p - 2, p)
        r = [(x * invl) % p for x in r]
        for i, pr in enumerate(R):
            if pr[lead]:
                f = pr[lead]
                R[i] = [(x - f * y) % p for x, y in zip(pr, r)]
        R.append(r)
        piv_cols.append(lead)
    free = [j for j in range(m) if j not in piv_cols]
    basis = []
    for fcol in free:
        x = [0] * m
        x[fcol] = 1
        for pc, pr in zip(piv_cols, R):
            x[pc] = (-pr[fcol]) % p
        basis.append(x)
    return basis


def struct_consts(F, B):
    cols = basis_cols(B)
    Bi = L.inv(B)
    n = len(cols)
    c = [[coords_in(B, Bi, F.mul(cols[i], cols[j])) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            assert all(Fr(v).denominator == 1 for v in c[i][j])
            c[i][j] = [int(v) for v in c[i][j]]
    return c


def p_radical(F, B, p):
    """Column basis of the p-radical I_p = {x in O : x^(p^j) in pO} of order O = span(B)."""
    n = F.n
    c = struct_consts(F, B)

    def mulc(x, y):
        out = [0] * n
        for i in range(n):
            if x[i]:
                for j in range(n):
                    if y[j]:
                        xy = x[i] * y[j]
                        for k in range(n):
                            out[k] = (out[k] + xy * c[i][j][k]) % p
        return out

    e = 1
    while p ** e < n:
        e += 1
    images = []
    for i in range(n):
        x = [int(i == k) for k in range(n)]
        for _ in range(e):
            res = None
            base = x
            k = p
            while k:
                if k & 1:
                    res = base if res is None else mulc(res, base)
                base = mulc(base, base)
                k >>= 1
            x = res
        images.append(x)
    A = [[images[j][i] for j in range(n)] for i in range(n)]
    ker = kernel_mod_p(A, p)
    cols = basis_cols(B)
    gens = [[p * v for v in w] for w in cols]
    for kv in ker:
        gens.append([sum(kv[j] * cols[j][r] for j in range(n)) for r in range(n)])
    return span_basis(gens, n)


def multiplier_ring(F, B, I, p):
    """Compute {x in k : x I subset I} as (1/p){y in O : y I subset p I}."""
    n = F.n
    Ocols = basis_cols(B)
    Icols = basis_cols(I)
    Ii = L.inv(I)
    A = []
    for m in range(n):
        imgs = [coords_in(I, Ii, F.mul(w, Icols[m])) for w in Ocols]
        for r in range(n):
            row = []
            for j in range(n):
                v = imgs[j][r]
                assert Fr(v).denominator == 1
                row.append(int(v))
            A.append(row)
    ker = kernel_mod_p(A, p)
    gens = [[p * v for v in w] for w in Ocols]
    for kv in ker:
        gens.append([sum(kv[j] * Ocols[j][r] for j in range(n)) for r in range(n)])
    Rp = span_basis(gens, n)
    return [[c / p for c in r] for r in Rp]


def prime_factors(m):
    m = abs(int(m))
    out = {}
    d = 2
    while d * d <= m:
        while m % d == 0:
            out[d] = out.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        out[m] = out.get(m, 0) + 1
    return out


def maximal_order(F, B0):
    """Pohst-Zassenhaus round-2 enlargement of order span(B0) to the maximal order."""
    B = B0
    log = []
    assert is_ring(F, B)
    while True:
        D = disc_of(F, B)
        assert D.denominator == 1
        changed = False
        for p, e in sorted(prime_factors(D).items()):
            if e < 2:
                continue
            while True:
                I = p_radical(F, B, p)
                R = multiplier_ring(F, B, I, p)
                idx = abs(L.det(B) / L.det(R))
                if idx == 1:
                    break
                assert idx.denominator == 1 and is_ring(F, R)
                log.append({"p": p, "index_gain": int(idx)})
                B = R
                changed = True
        if not changed:
            return B, log


def invariant_span(mats, v, p):
    """F_p-span of the orbit of v under the algebra generated by integer matrices mats."""
    n = len(v)
    basis = []
    pivots = []

    def reduce(w):
        w = [x % p for x in w]
        for pc, b in zip(pivots, basis):
            if w[pc]:
                f = w[pc]
                w = [(x - f * y) % p for x, y in zip(w, b)]
        return w

    def add(w):
        w = reduce(w)
        lead = next((j for j in range(n) if w[j]), None)
        if lead is None:
            return False
        iv = pow(w[lead], p - 2, p)
        w = [(x * iv) % p for x in w]
        for i, b in enumerate(basis):
            if b[lead]:
                f = b[lead]
                basis[i] = [(x - f * y) % p for x, y in zip(b, w)]
        basis.append(w)
        pivots.append(lead)
        return True

    queue = [list(v)]
    add(v)
    while queue:
        w = queue.pop()
        for A in mats:
            Aw = [sum(A[r][c] * w[c] for c in range(n)) % p for r in range(n)]
            if add(Aw):
                queue.append(Aw)
    return tuple(sorted(tuple(b) for b in basis))


def projective_points(n, p):
    """One representative (first nonzero coordinate 1) for every line in F_p^n."""
    for lead in range(n):
        for tail in itertools.product(range(p), repeat=n - lead - 1):
            yield tuple([0] * lead + [1] + list(tail))


def _in_span(S, w, p):
    n = len(w)
    w = [x % p for x in w]
    for b in S:
        lead = next(j for j in range(n) if b[j])
        if w[lead]:
            f = w[lead]
            w = [(x - f * y) % p for x, y in zip(w, b)]
    return not any(w)


def minimal_invariant_subspaces(mats, n, p):
    """All minimal nonzero F_p^n subspaces invariant under mats, by exhaustive cyclic-span search."""
    spans = set()
    for v in projective_points(n, p):
        spans.add(invariant_span(mats, v, p))
    spans = sorted(spans, key=len)
    out = []
    for S in spans:
        if not any(len(T) < len(S) and all(_in_span(S, b, p) for b in T) for T in spans):
            out.append(S)
    return out


def maximal_submodules(Lb, gens_ambient, p):
    """All maximal sublattices of L containing pL and stable under gens_ambient (via dual action)."""
    n = len(Lb)
    Li = L.inv(Lb)
    mats = []
    for G in gens_ambient:
        A = L.mmul(Li, L.mmul(G, Lb))
        assert all(Fr(x).denominator == 1 for r in A for x in r), "lattice is not stable"
        mats.append([[int(x) % p for x in r] for r in A])
    dual_mats = [[[A[c][r] for c in range(n)] for r in range(n)] for A in mats]
    out = []
    for S in minimal_invariant_subspaces(dual_mats, n, p):
        ker = kernel_mod_p([list(r) for r in S], p)
        gens = [[p * Lb[r][j] for r in range(n)] for j in range(n)]
        for kv in ker:
            gens.append([sum(Lb[r][j] * kv[j] for j in range(n)) for r in range(n)])
        out.append(L.lattice_cols(gens))
    return out


def hnf_key(Bm):
    rows = L.hnf_basis([[int(x) for x in L.col(Bm, j)] for j in range(len(Bm[0]))])
    return tuple(tuple(r) for r in rows)
