"""Minkowski-bound ideal enumeration and certified ideal-class representatives.

Derived from the prior internal arithmetic engine (MIT license).
"""
from fractions import Fraction as Fr
from math import isqrt
from . import linalg as L
from . import fields as NF

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


def sqrt_upper(x):
    """Exact rational upper bound for sqrt(x), x >= 0 rational."""
    x = Fr(x)
    s = Fr(isqrt(x.numerator * 10 ** 12 // x.denominator) + 1, 10 ** 6)
    assert s * s >= x
    return s


PI_LOWER = Fr(314159, 100000)


def minkowski_bound(n, r2, d):
    fact = 1
    for i in range(2, n + 1):
        fact *= i
    return Fr(fact, n ** n) * (Fr(4) / PI_LOWER) ** r2 * sqrt_upper(abs(d))


def primes_upto(bound):
    out = []
    for p in range(2, int(bound) + 1):
        if all(p % q for q in range(2, isqrt(p) + 1)):
            out.append(p)
    return out


class FieldData:
    def __init__(self, fpoly):
        self.F = F = NF.Field(fpoly)
        n = F.n
        gens = [F.pow(F.beta, i) for i in range(n)] + [F.pow(F.betap, i) for i in range(n)]
        prods = [F.mul(a, b) for a in gens for b in gens]
        self.A0 = NF.span_basis(gens + prods, n)
        self.O, self.olog = NF.maximal_order(F, self.A0)
        self.Oi = L.inv(self.O)
        self.disc = NF.disc_of(F, self.O)
        self.n = n
        self.Ocols = NF.basis_cols(self.O)
        self.mult_O = []
        for w in self.Ocols:
            M = L.mmul(self.Oi, L.mmul(F.mulmat(w), self.O))
            assert all(Fr(x).denominator == 1 for r in M for x in r)
            self.mult_O.append([[int(x) for x in r] for r in M])
        self.B = minkowski_bound(n, n // 2, self.disc)
        self.eps = None

    def to_pow(self, Ib):
        return L.mmul(self.O, Ib)

    def norm_ideal(self, Ib):
        return abs(L.det(Ib))

    def prime_ideals(self, p):
        return NF.maximal_submodules(L.ident(self.n), self.mult_O, p)

    def ideal_mul(self, Ia, Ib):
        F = self.F
        ca = NF.basis_cols(self.to_pow(Ia))
        cb = NF.basis_cols(self.to_pow(Ib))
        prods = [NF.coords_in(self.O, self.Oi, F.mul(a, b)) for a in ca for b in cb]
        assert all(Fr(x).denominator == 1 for v in prods for x in v)
        return L.lattice_cols([[int(x) for x in v] for v in prods])

    def all_ideals_upto(self):
        primes = []
        for p in primes_upto(self.B):
            for P in self.prime_ideals(p):
                if self.norm_ideal(P) <= self.B:
                    primes.append(P)
        self.primes = primes
        unit = L.ident(self.n)
        seen = {NF.hnf_key(unit): unit}
        frontier = [unit]
        while frontier:
            new = []
            for I in frontier:
                for P in primes:
                    if self.norm_ideal(I) * self.norm_ideal(P) <= self.B:
                        J = self.ideal_mul(I, P)
                        k = NF.hnf_key(J)
                        if k not in seen:
                            seen[k] = J
                            new.append(J)
            frontier = new
        return list(seen.values())

    def real_unit(self):
        F = self.F
        Y = [a + b for a, b in zip(F.beta, F.betap)]
        cp = F.charpoly(Y)
        c1 = cp[3] / 2
        c0 = (cp[2] - c1 * c1) / 2
        t = -c1
        D = t * t - 4 * c0
        rD = [2 * y for y in Y]
        rD[0] -= t
        for b in range(1, 200000):
            for sgn in (4, -4):
                a2 = D * b * b + sgn
                if a2 <= 0:
                    continue
                a = isqrt(int(a2))
                if a * a != a2:
                    continue
                u = [Fr(b, 2) * c for c in rD]
                u[0] += Fr(a, 2)
                cu = NF.coords_in(self.O, self.Oi, u)
                if all(Fr(x).denominator == 1 for x in cu) and abs(F.norm(u)) == 1:
                    e_up = (a + b * sqrt_upper(D)) / 2
                    self.eps = u
                    self.eps_info = {"a": a, "b": b, "D": int(D), "e_upper": str(e_up)}
                    self.e_bound = e_up + 1
                    return
        raise RuntimeError("no real unit found")

    def trace_gram(self, colsP):
        F = self.F
        return [[F.trace(F.mul(a, F.conj(b))) for b in colsP] for a in colsP]

    def colon(self, Ib, Ia):
        F = self.F
        Bp = self.to_pow(Ib)
        Bpi = L.inv(Bp)
        rows = []
        for alpha in NF.basis_cols(self.to_pow(Ia)):
            rows.extend(L.mmul(Bpi, F.mulmat(alpha)))
        R = NF.span_basis(rows, self.n)
        return L.inv(L.tr(R))

    def equivalent(self, Ia, Ib):
        F = self.F
        n0 = self.norm_ideal(Ib) / self.norm_ideal(Ia)
        C = self.colon(Ib, Ia)
        cols = NF.basis_cols(C)
        G = self.trace_gram(cols)
        if self.n == 2:
            bound = 2 * n0
        else:
            if self.eps is None:
                self.real_unit()
            bound = 2 * sqrt_upper(n0) * self.e_bound
        for v, _ in L.short_vectors(G, bound):
            x = [sum(cols[j][r] * v[j] for j in range(self.n)) for r in range(self.n)]
            if abs(F.norm(x)) == n0:
                xa = [NF.coords_in(self.O, self.Oi, F.mul(x, a)) for a in NF.basis_cols(self.to_pow(Ia))]
                assert all(Fr(c).denominator == 1 for w in xa for c in w)
                J = L.lattice_cols([[int(c) for c in w] for w in xa])
                assert NF.hnf_key(J) == NF.hnf_key(Ib)
                return x
        return None

    def classes(self):
        ideals = sorted(self.all_ideals_upto(), key=lambda I: (self.norm_ideal(I), NF.hnf_key(I)))
        reps = []
        member = []
        for I in ideals:
            found = None
            for ci, R in enumerate(reps):
                x = self.equivalent(R, I)
                if x is not None:
                    found = (ci, x)
                    break
            if found is None:
                reps.append(I)
                member.append({"ideal": NF.hnf_key(I), "norm": int(self.norm_ideal(I)), "class": len(reps) - 1,
                               "witness": None})
            else:
                member.append({"ideal": NF.hnf_key(I), "norm": int(self.norm_ideal(I)), "class": found[0],
                               "witness": [str(c) for c in found[1]]})
        self.reps = reps
        self.members = member
        return reps
