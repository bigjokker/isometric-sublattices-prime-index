"""Odd-prime minimal invariant subspace acceleration via characteristic-polynomial kernels.

For odd q with beta * beta' = 4 I (mod q), beta' is a polynomial in beta mod q, so minimal
invariant subspaces are cyclic spans inside ker(p(T)) for irreducible factors p of the charpoly.
Cross-checked against exhaustive brute force whenever q^n <= BRUTE_LIMIT.
Derived from the prior internal arithmetic engine (MIT license).
"""
import itertools
from fractions import Fraction as Fr

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")

BRUTE_LIMIT = 20000
STATS = {"fast_calls": 0, "cross_checked": 0}


def pmod(a, q):
    a = [x % q for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def pdivmod(a, b, q):
    a = pmod(a, q)
    b = pmod(b, q)
    inv = pow(b[-1], q - 2, q)
    out = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        c = (a[-1] * inv) % q
        k = len(a) - len(b)
        out[k] = c
        for i, y in enumerate(b):
            a[k + i] = (a[k + i] - c * y) % q
        a = pmod(a, q)
        if len(a) < len(b):
            break
    return pmod(out, q), a


def charpoly_mod(T, q, nf_mod):
    cp = nf_mod.charpoly(T)
    return [int(Fr(c)) % q for c in cp]


def factor_small(f, q):
    """Distinct irreducible factors of monic f (degree <= 5) over F_q."""
    f = pmod(f, q)
    facs = []
    for r in range(q):
        lin = [(-r) % q, 1]
        while len(f) > 1:
            qq, rem = pdivmod(f, lin, q)
            if any(rem):
                break
            if lin not in facs:
                facs.append(lin)
            f = qq
    if len(f) - 1 >= 4:
        for a in range(q):
            for b in range(q):
                quad = [b, a, 1]
                while len(f) - 1 >= 2:
                    qq, rem = pdivmod(f, quad, q)
                    if any(rem):
                        break
                    if quad not in facs:
                        facs.append(quad)
                    f = qq
    if len(f) - 1 >= 1 and f not in facs:
        facs.append(f)
    return facs


def mat_poly(p, T, q):
    n = len(T)
    R = [[0] * n for _ in range(n)]
    for c in reversed(p):
        R = [[(sum(R[i][k] * T[k][j] for k in range(n)) + (c if i == j else 0)) % q for j in range(n)] for i in range(n)]
    return R


def fast_minimal(T, n, q, nf_mod):
    STATS["fast_calls"] += 1
    out = set()
    for p in factor_small(charpoly_mod(T, q, nf_mod), q):
        P = mat_poly(p, T, q)
        ker = nf_mod.kernel_mod_p(P, q)
        if not ker:
            continue
        d = len(p) - 1
        if len(ker) == d:
            out.add(nf_mod.invariant_span([T], ker[0], q))
            continue
        if q ** len(ker) > 2 * 10 ** 6:
            raise RuntimeError("kernel too large for enumeration: q=%d dim=%d" % (q, len(ker)))
        for coeffs in itertools.product(range(q), repeat=len(ker)):
            if not any(coeffs):
                continue
            v = [sum(c * kv[j] for c, kv in zip(coeffs, ker)) % q for j in range(n)]
            out.add(nf_mod.invariant_span([T], v, q))
    return sorted(out, key=len)


def install(nf_mod):
    """Wrap nf_mod.minimal_invariant_subspaces idempotently."""
    if getattr(nf_mod, "_fastsub_installed", False):
        return
    original = nf_mod.minimal_invariant_subspaces

    def wrapper(mats, n, p):
        if p == 2 or len(mats) != 2:
            return original(mats, n, p)
        prod = [[sum(mats[0][i][k] * mats[1][k][j] for k in range(n)) % p for j in range(n)] for i in range(n)]
        if prod != [[(4 * int(i == j)) % p for j in range(n)] for i in range(n)]:
            return original(mats, n, p)
        res = fast_minimal(mats[0], n, p, nf_mod)
        for S in res:
            for A in mats:
                for b in S:
                    Ab = [sum(A[r][c] * b[c] for c in range(n)) % p for r in range(n)]
                    assert nf_mod._in_span(S, Ab, p), "returned subspace not invariant under all generators"
        if p ** n <= BRUTE_LIMIT:
            ref = original(mats, n, p)
            assert sorted(ref) == sorted(res), ("fast/brute subspace mismatch", p, n)
            STATS["cross_checked"] += 1
        return res

    nf_mod.minimal_invariant_subspaces = wrapper
    nf_mod._fastsub_installed = True
