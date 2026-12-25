"""Factor list and index-two Weil-type enumeration for ranks 2-5.

beta = 2g and beta' = 2g^{-1} are endomorphisms with beta * beta' = 4, so every root of the
characteristic polynomial of beta has absolute value 2 and roots are closed under z -> 4/z.
Derived from the prior internal arithmetic engine (MIT license).
"""
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")

QUADS = [(a,) for a in range(-3, 4)]


def quad_poly(a):
    return [4, -a, 1]


def quart_poly(t, s):
    return [16, -4 * t, s, -t, 1]


def is_square(D):
    return D >= 0 and isqrt(D) ** 2 == D


def quartics_by_criterion():
    out = []
    for t in range(-7, 8):
        for s in range(-24, 25):
            D = t * t - 4 * (s - 8)
            if 0 < D < (8 - abs(t)) ** 2 and not is_square(D):
                out.append((t, s))
    return out


def roots(coeffs_low):
    """Durand-Kerner numerical root approximation (used solely in optional box cross-check)."""
    n = len(coeffs_low) - 1
    c = [complex(x) for x in coeffs_low]
    z = [complex(0.4, 0.9) ** k for k in range(n)]
    for _ in range(2000):
        nz = []
        for i in range(n):
            num = sum(c[k] * z[i] ** k for k in range(n + 1))
            den = 1
            for j in range(n):
                if j != i:
                    den *= (z[i] - z[j])
            nz.append(z[i] - num / den)
        z = nz
    return z


def has_rational_root(cl):
    c0 = cl[0]
    if c0 == 0:
        return True
    for d in range(1, abs(c0) + 1):
        if c0 % d == 0:
            for r in (d, -d):
                if sum(cl[k] * r ** k for k in range(len(cl))) == 0:
                    return True
    return False


def has_quadratic_factor(cl):
    c0, c1, c2, c3, _ = cl
    for b in range(-abs(c0), abs(c0) + 1):
        if b == 0 or c0 % b:
            continue
        d = c0 // b
        for a in range(-40, 41):
            c = c3 - a
            if a * d + b * c == c1 and b + d + a * c == c2:
                return True
    return False


def box_crosscheck():
    found = []
    for t in range(-8, 9):
        for s in range(-24, 25):
            cl = quart_poly(t, s)
            if has_rational_root(cl) or has_quadratic_factor(cl):
                continue
            rs = roots(cl)
            if all(abs(abs(r) - 2) < 1e-7 for r in rs):
                found.append((t, s))
    return found


def factor_list():
    facs = [("L", (2,)), ("L", (-2,))]
    facs += [("Q", q) for q in QUADS]
    facs += [("F", ts) for ts in quartics_by_criterion()]
    return facs


def fac_poly(f):
    kind, par = f
    if kind == "L":
        return [-par[0], 1]
    if kind == "Q":
        return quad_poly(par[0])
    return quart_poly(*par)


def fac_name(f):
    kind, par = f
    if kind == "L":
        return "x-2" if par[0] == 2 else "x+2"
    if kind == "Q":
        a = par[0]
        return "x^2%+dx+4" % (-a) if a else "x^2+4"
    t, s = par
    return "x^4%+dx^3%+dx^2%+dx+16" % (-t, s, -4 * t)


def types_rank(n):
    """Multisets of factors of total degree n containing at least one nonlinear factor."""
    facs = factor_list()
    deg = {f: len(fac_poly(f)) - 1 for f in facs}
    out = []

    def rec(start, remaining, cur):
        if remaining == 0:
            if any(deg[f] > 1 for f in cur):
                out.append(tuple(cur))
            return
        for i in range(start, len(facs)):
            f = facs[i]
            if deg[f] <= remaining:
                rec(i, remaining - deg[f], cur + [f])

    rec(0, n, [])
    return out
