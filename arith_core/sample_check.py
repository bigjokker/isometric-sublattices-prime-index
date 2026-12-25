"""Standalone checker for literal lattice pair and mod-k sublattice sample certificates.

INDEPENDENT CHECKER: imports ONLY the Python standard library (nothing from hull_engine, fields, classes,
or linalg). Uses exact integer isqrt in Fincke-Pohst short-vector enumeration. Assertions are required.

Two certificate kinds:
  "pair"             : positive definite integral Gram G on P = Z^n and even characteristic (a, b).
  "sublattices_mod_k": positive definite integral Gram G on Z^n, modulus k >= 2, two primitive rows r1, r2.

Derived from the prior internal sample checker (MIT license).
"""
import json
import sys
from fractions import Fraction as Fr
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def tr(A):
    return [list(r) for r in zip(*A)]


def eye(n):
    return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]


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


def gram(B, G):
    return mul(mul(tr(B), G), B)


def basis_of(gens):
    rows = [list(map(int, g)) for g in gens if any(g)]
    n = len(rows[0])
    out = []
    for c in range(n):
        piv, rest = None, []
        for r in rows:
            if r[c] == 0:
                rest.append(r)
            elif piv is None:
                piv = r
            else:
                a, b = piv, r
                while b[c]:
                    q = a[c] // b[c]
                    a = [x - q * y for x, y in zip(a, b)]
                    a, b = b, a
                piv = a
                if any(b):
                    rest.append(b)
        out.append(piv)
        rows = rest
    return tr([[Fr(x) for x in v] for v in out])


def inside(B1, B2):
    X = mul(inv(B2), B1)
    return all(x.denominator == 1 for r in X for x in r)


def same(B1, B2):
    return inside(B1, B2) and inside(B2, B1)


def scaled_int(A):
    den = 1
    for r in A:
        for x in r:
            d = Fr(x).denominator
            den = den * d // gcd(den, d)
    Ai = [[int(Fr(x) * den) for x in r] for r in A]
    g = 0
    for r in Ai:
        for x in r:
            g = gcd(g, x)
    return [[x // g for x in r] for r in Ai]


def lll(A):
    n = len(A)
    A = [[Fr(x) for x in r] for r in A]
    U = [[int(i == j) for j in range(n)] for i in range(n)]

    def gso():
        mu = [[Fr(0)] * n for _ in range(n)]
        bs = [Fr(0)] * n
        for i in range(n):
            for j in range(i):
                mu[i][j] = (A[i][j] - sum(mu[j][k] * mu[i][k] * bs[k] for k in range(j))) / bs[j]
            bs[i] = A[i][i] - sum(mu[i][k] ** 2 * bs[k] for k in range(i))
        return mu, bs

    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            mu, _ = gso()
            q = round(mu[k][j])
            if q:
                for r in U:
                    r[k] -= q * r[j]
                for r in range(n):
                    A[r][k] -= q * A[r][j]
                for c in range(n):
                    A[k][c] -= q * A[j][c]
        mu, bs = gso()
        if bs[k] >= (Fr(3, 4) - mu[k][k - 1] ** 2) * bs[k - 1]:
            k += 1
        else:
            for r in A:
                r[k], r[k - 1] = r[k - 1], r[k]
            A[k], A[k - 1] = A[k - 1], A[k]
            for r in U:
                r[k], r[k - 1] = r[k - 1], r[k]
            k = max(k - 1, 1)
    return U


def _exact_interval(center, rad_sq):
    if rad_sq < 0:
        return 1, 0
    c = Fr(center)
    r = Fr(rad_sq)
    a, b = c.numerator, c.denominator
    u = isqrt(r.numerator * b * b // r.denominator)
    return (a - u) // b - 1, (a + u) // b + 1


def short_vectors(A, bound):
    """All nonzero integer x with x^t A x <= bound (A positive definite integral). Exact isqrt bounds."""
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
    x, out = [0] * n, []

    def rec(i, rem):
        c = -sum(q[i][j] * x[j] for j in range(i + 1, n))
        lo, hi = _exact_interval(c, rem / q[i][i])
        for v in range(lo, hi + 1):
            t = q[i][i] * (v - c) ** 2
            if t <= rem:
                x[i] = v
                if i == 0:
                    if any(x):
                        out.append(tuple(x))
                else:
                    rec(i - 1, rem - t)
        x[i] = 0

    rec(n - 1, Fr(bound))
    return [(v, sum(A[i][j] * v[i] * v[j] for i in range(n) for j in range(n))) for v in out]


def isometries(B1, B2, G):
    """All ambient maps g with g(lattice B1) = lattice B2 and g^t G g = G."""
    U1, U2 = lll(scaled_int(gram(B1, G))), lll(scaled_int(gram(B2, G)))
    R1 = mul(B1, [[Fr(x) for x in r] for r in U1])
    R2 = mul(B2, [[Fr(x) for x in r] for r in U2])
    A1, A2 = gram(R1, G), gram(R2, G)
    if det(A1) != det(A2):
        return []
    s = scaled_int(A1)
    sc = A1[0][0] / s[0][0] if s[0][0] else None
    A1i = s
    A2i = [[x / sc for x in r] for r in A2]
    if any(Fr(x).denominator != 1 for r in A2i for x in r):
        return []
    A2i = [[int(x) for x in r] for r in A2i]
    n = len(G)
    vecs = short_vectors(A2i, max(A1i[i][i] for i in range(n)))
    cand = [[v for v, nv in vecs if nv == A1i[j][j]] for j in range(n)]
    Bv = {v: [sum(A2i[i][k] * v[k] for k in range(n)) for i in range(n)] for v, _ in vecs}
    sols, chosen = [], []

    def rec(j):
        if j == n:
            sols.append(tr([list(c) for c in chosen]))
            return
        for v in cand[j]:
            if all(sum(w[k] * Bv[v][k] for k in range(n)) == A1i[i][j] for i, w in enumerate(chosen)):
                chosen.append(v)
                rec(j + 1)
                chosen.pop()

    rec(0)
    R1i = inv(R1)
    gs = []
    for X in sols:
        g = mul(mul(R2, [[Fr(x) for x in r] for r in X]), R1i)
        assert gram(g, G) == [[Fr(x) for x in r] for r in G]
        gs.append(g)
    return gs


def frac_matrix(M):
    return [[Fr(x) for x in r] for r in M]


def pair_lattices(a, b):
    n = len(a)
    i0 = b.index(1)
    E = [[int(i == j) for j in range(n)] for i in range(n)]
    ker = [[2 * x for x in E[j]] for j in range(n)] + [E[j] for j in range(n) if b[j] == 0] + \
          [[E[j][i] + E[i0][i] for i in range(n)] for j in range(n) if b[j] == 1 and j != i0]
    dbl = [[2 * x for x in v] for v in ker]
    half = lambda B: [[x / 2 for x in r] for r in B]
    Cg = dbl + [list(a)]
    Fg = dbl + [[a[i] + 2 * E[i0][i] for i in range(n)]]
    return {
        "P": eye(n),
        "I": half(basis_of(dbl)),
        "C": half(basis_of(Cg)),
        "F": half(basis_of(Fg)),
        "S": half(basis_of(Cg + Fg)),
    }


def check_pair(c):
    G = frac_matrix(c["G"])
    a, b = c["a"], c["b"]
    n = len(G)
    pd = all(det([r[:k] for r in G[:k]]) > 0 for k in range(1, n + 1))
    res = {"det_P": str(det(G)), "positive_definite": pd}
    if not pd:
        res["valid_label"] = False
        return res
    if len(a) != n or len(b) != n or not all(x in (0, 1) for x in a + b):
        res["valid_label"] = False
        return res
    if not (any(a) and any(b)) or sum(x * y for x, y in zip(a, b)) % 2:
        res["valid_label"] = False
        return res
    res["valid_label"] = True
    lat = pair_lattices(a, b)
    gs = isometries(lat["C"], lat["F"], G)
    ex = sum(same(mul(g, lat["F"]), lat["C"]) for g in gs)
    fix = sum(same(mul(g, lat["I"]), lat["I"]) for g in gs)
    res.update({
        "iso_C_to_F": len(gs),
        "exchanges": ex,
        "fixing_I": fix,
        "moving_I": len(gs) - fix,
        "level": "L1" if ex else "L2" if fix else "L3" if gs else "nonisometric",
    })
    for nm in c.get("aut", []):
        res["aut_" + nm] = len(isometries(lat[nm], lat[nm], G))
    if "witness" in c:
        W = frac_matrix(c["witness"])
        iso = gram(W, G) == G
        res["witness_is_isometry_C_to_F"] = iso and same(mul(W, lat["C"]), lat["F"])
        res["witness_fixes_I"] = same(mul(W, lat["I"]), lat["I"])
    if "coset_cap" in c:
        U = lll(scaled_int(gram(lat["S"], G)))
        R = mul(lat["S"], [[Fr(x) for x in r] for r in U])
        A = gram(R, G)
        s = scaled_int(A)
        sc = A[0][0] / s[0][0]
        cnt = {}
        iI, iC, iF = inv(lat["I"]), inv(lat["C"]), inv(lat["F"])
        for v, nv in short_vectors(s, Fr(c["coset_cap"]) / sc):
            x = [[sum(R[i][k] * v[k] for k in range(n))] for i in range(n)]
            if all(y.denominator == 1 for r in mul(iI, x) for y in r):
                continue
            key = nv * sc
            if all(y.denominator == 1 for r in mul(iC, x) for y in r):
                cnt[key] = cnt.get(key, 0) + 1
            elif all(y.denominator == 1 for r in mul(iF, x) for y in r):
                cnt[key] = cnt.get(key, 0) - 1
        res["signed_shells_zero_through_cap"] = all(v == 0 for v in cnt.values())
    return res


def check_mod_k(c):
    G = frac_matrix(c["G"])
    n, k = len(G), c["k"]
    if k < 2:
        raise ValueError("modulus k must be >= 2")
    E = [[int(i == j) for j in range(n)] for i in range(n)]
    Ks = []
    for r in c["rows"]:
        if len(r) != n:
            raise ValueError("congruence row length mismatch")
        if gcd(k, *r) != 1:
            return {
                "det_G": str(det(G)),
                "primitive_rows": False,
                "reason": "row %r is not primitive modulo %d" % (r, k),
            }
        j0 = next((j for j in range(n) if r[j] % k and gcd(r[j], k) == 1), None)
        if j0 is None:
            return {
                "det_G": str(det(G)),
                "primitive_rows": False,
                "reason": "row %r has no coordinate invertible modulo %d" % (r, k),
            }
        inv_r = pow(r[j0], -1, k)
        gens = [[k * x for x in E[j]] for j in range(n)]
        gens += [[E[j][i] - (r[j] * inv_r % k) * E[j0][i] for i in range(n)] for j in range(n) if j != j0]
        B = basis_of(gens)
        assert all(sum(r[i] * B[i][j] for i in range(n)) % k == 0 for j in range(n))
        Ks.append(B)
    autG = isometries(eye(n), eye(n), G)
    isos = isometries(Ks[0], Ks[1], G)
    res = {
        "det_G": str(det(G)),
        "index_K1": str(abs(det(Ks[0]))),
        "index_K2": str(abs(det(Ks[1]))),
        "distinct": not same(Ks[0], Ks[1]),
        "aut_G": len(autG),
        "iso_K1_to_K2": len(isos),
        "conjugate_under_Aut": any(same(mul(g, Ks[0]), Ks[1]) for g in autG),
    }
    if "witness" in c:
        W = frac_matrix(c["witness"])
        res["witness_is_isometry_K1_to_K2"] = gram(W, G) == G and same(mul(W, Ks[0]), Ks[1])
    return res


def check_one(c):
    res = check_pair(c) if c["kind"] == "pair" else check_mod_k(c)
    exp = c.get("expect", {})
    mism = {k: (v, res.get(k)) for k, v in exp.items() if res.get(k) != v}
    ok = (not mism) if not c.get("expect_fail") else bool(mism)
    return ok, res, mism


def check_files(paths, verbose=False):
    bad = 0
    details = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            data = json.load(fh)
        ok, res, mism = check_one(data)
        bad += not ok
        details.append({"name": data.get("name", str(p)), "ok": ok, "expect_fail": bool(data.get("expect_fail")), "mism": list(mism)})
        if verbose:
            label = "PASS " if ok else "FAIL "
            extra = " (deliberately wrong input rejected)" if data.get("expect_fail") and ok else ""
            print(label + data.get("name", str(p)) + extra)
            print("   ", json.dumps(res, default=str))
            if mism:
                print("    differs from expect:", json.dumps(mism, default=str))
    return {"total": len(details), "passed": len(details) - bad, "failed": bad, "details": details}


if __name__ == "__main__":
    out = check_files(sys.argv[1:], verbose=True)
    raise SystemExit(1 if out["failed"] else 0)
