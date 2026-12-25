"""Standalone positive-witness checker for index-two presentations by Weil type.

INDEPENDENT CHECKER: imports ONLY the Python standard library (nothing from hull_engine, fields, classes,
or linalg). Assertions are required (do not run Python with -O or -OO).

Each certificate is expressed in lattice coordinates C = Z^n, with rational matrices g (F = g Z^n),
h (claimed witness), and P (positive definite form in F(g)):
  kind "exchange": h Z^n = g Z^n and h (g Z^n) = Z^n;
  kind "cycle"   : h Z^n = g Z^n, h I = I for I = Z^n cap g Z^n, and h^2 + h + I = 0 on Q^n.

Derived from the prior internal positive-witness reader (MIT license).
"""
import json
import sys
from fractions import Fraction as Fr
from math import gcd

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def F_(x):
    return Fr(x)


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def T(A):
    return [list(r) for r in zip(*A)]


def inverse(A):
    n = len(A)
    M = [[F_(x) for x in r] + [F_(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]


def determinant(A):
    n = len(A)
    M = [[F_(x) for x in r] for r in A]
    d = F_(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return F_(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return d


def integral(A):
    return all(F_(x).denominator == 1 for r in A for x in r)


def lattice_sum_basis(cols, n):
    den = 1
    for v in cols:
        for x in v:
            d = F_(x).denominator
            den = den * d // gcd(den, d)
    rows = [[int(F_(x) * den) for x in v] for v in cols]
    basis = []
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
            while b[c]:
                q = a[c] // b[c]
                a = [x - q * y for x, y in zip(a, b)]
                a, b = b, a
            piv = a
            if any(b):
                rest.append(b)
        assert piv is not None, "rank deficient"
        basis.append(piv)
        rows = rest
    assert not any(any(r) for r in rows)
    return T([[Fr(x, den) for x in r] for r in basis])


def cols_of(B):
    return [[B[i][j] for i in range(len(B))] for j in range(len(B[0]))]


def lat_intersection(B1, B2):
    n = len(B1)
    D1, D2 = T(inverse(B1)), T(inverse(B2))
    S = lattice_sum_basis(cols_of(D1) + cols_of(D2), n)
    return T(inverse(S))


def contains(Big, Small):
    return integral(mm(inverse(Big), Small))


def nullspace(rows, m):
    M = [[F_(x) for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(m):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    out = []
    for fc in [c for c in range(m) if c not in piv]:
        x = [F_(0)] * m
        x[fc] = F_(1)
        for i, pc in enumerate(piv):
            x[pc] = -M[i][fc]
        out.append(x)
    return out


def g_invariant_forms(g):
    n = len(g)
    idx = [(i, j) for i in range(n) for j in range(i, n)]

    def sym(v):
        B = [[F_(0)] * n for _ in range(n)]
        for (i, j), x in zip(idx, v):
            B[i][j] = x
            B[j][i] = x
        return B

    rows = [[F_(0)] * len(idx) for _ in range(n * n)]
    for k in range(len(idx)):
        e = [0] * len(idx)
        e[k] = 1
        B = sym(e)
        D = mm(T(g), mm(B, g))
        for a in range(n):
            for b in range(n):
                rows[a * n + b][k] = D[a][b] - B[a][b]
    return [sym(v) for v in nullspace(rows, len(idx))]


def positive_definite(P):
    n = len(P)
    return all(determinant([r[:k] for r in P[:k]]) > 0 for k in range(1, n + 1))


def check(cert):
    n = len(cert["g"])
    g = [[F_(x) for x in r] for r in cert["g"]]
    h = [[F_(x) for x in r] for r in cert["h"]]
    P = [[F_(x) for x in r] for r in cert["P"]]
    eye = [[F_(int(i == j)) for j in range(n)] for i in range(n)]
    C = eye
    Fl = g
    Il = lat_intersection(C, Fl)
    idxC = abs(determinant(Il) / determinant(C))
    idxF = abs(determinant(Il) / determinant(Fl))
    if not (idxC == 2 and idxF == 2):
        return False, "index %s/%s" % (idxC, idxF)
    forms = g_invariant_forms(g)
    for B in forms:
        if mm(T(h), mm(B, h)) != B:
            return False, "h does not preserve a g-invariant form"
    if mm(T(g), mm(P, g)) != P or not positive_definite(P):
        return False, "positive form check"
    hC = mm(h, C)
    if not (contains(Fl, hC) and contains(hC, Fl)):
        return False, "h C != F"
    kind = cert["kind"]
    if kind == "exchange":
        hF = mm(h, Fl)
        if not (contains(C, hF) and contains(hF, C)):
            return False, "h F != C"
    elif kind == "cycle":
        h2 = mm(h, h)
        if any(h2[i][j] + h[i][j] + eye[i][j] != 0 for i in range(n) for j in range(n)):
            return False, "h^2+h+1 != 0"
        hI = mm(h, Il)
        if not (contains(Il, hI) and contains(hI, Il)):
            return False, "h I != I"
    else:
        return False, "unknown kind"
    return True, "%s ok, dim F(g) = %d" % (kind, len(forms))


def check_files(paths, verbose=False):
    allok = True
    total = 0
    kinds = {}
    rejected = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            data = json.load(fh)
        certs = data["certificates"] if isinstance(data, dict) else data
        for c in certs:
            ok, msg = check(c)
            total += 1
            kinds[c["kind"]] = kinds.get(c["kind"], 0) + 1
            exp = c.get("expect", "PASS")
            good = (ok and exp == "PASS") or ((not ok) and exp == "FAIL")
            if not good:
                allok = False
                rejected.append({"file": str(p), "id": c.get("id"), "ok": ok, "msg": msg})
                if verbose:
                    print("UNEXPECTED", p, c.get("id"), ok, msg)
            elif verbose and exp == "FAIL":
                print("rejected as expected:", c.get("id"), msg)
    return {"certificates": total, "kinds": kinds, "all_as_expected": allok, "unexpected": rejected}


if __name__ == "__main__":
    res = check_files(sys.argv[1:])
    print(json.dumps(res))
    raise SystemExit(0 if res["all_as_expected"] else 1)
