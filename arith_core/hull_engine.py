"""Hull construction, conductor exponent, local descent, CRT recombination, and common group U.

For a Weil type (multiset of factors of the charpoly of beta = 2g) and a tuple of ideal-class
representatives, constructs the maximal-order hull Lambda, enumerates all saturated A-stable
index-two lattices M (pruned or unpruned), computes U(Lambda), and tests exchanges / cycles.
Derived from the prior internal arithmetic engine (MIT license).
"""
from fractions import Fraction as Fr
from math import gcd
from . import linalg as L
from . import fields as NF
from . import classes as CL
from . import weil_types as T
from . import subspace_fast

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")

subspace_fast.install(NF)

FIELD_CACHE = {}


def field_data(f):
    if f not in FIELD_CACHE:
        fd = CL.FieldData(T.fac_poly(f))
        if fd.n > 1:
            fd.classes()
        else:
            fd.reps = [L.ident(1)]
            fd.members = []
        FIELD_CACHE[f] = fd
    return FIELD_CACHE[f]


def rational_nullspace(A, ncols):
    M = [[Fr(x) for x in r] for r in A]
    piv = []
    r = 0
    for c in range(ncols):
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
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fc in free:
        x = [Fr(0)] * ncols
        x[fc] = Fr(1)
        for i, pc in enumerate(piv):
            x[pc] = -M[i][fc]
        basis.append(x)
    return basis


def invariant_forms(g):
    """Rational basis of symmetric matrices B with g^T B g = B."""
    n = len(g)
    idx = [(i, j) for i in range(n) for j in range(i, n)]

    def sym(vec):
        B = [[Fr(0)] * n for _ in range(n)]
        for (i, j), v in zip(idx, vec):
            B[i][j] = v
            B[j][i] = v
        return B

    rows = [[Fr(0)] * len(idx) for _ in range(n * n)]
    for k in range(len(idx)):
        e = [0] * len(idx)
        e[k] = 1
        B = sym(e)
        D = L.mmul(L.tr(g), L.mmul(B, g))
        for a in range(n):
            for b in range(n):
                rows[a * n + b][k] = D[a][b] - B[a][b]
    return [sym(v) for v in rational_nullspace(rows, len(idx))]


def dual_basis(B):
    return L.tr(L.inv(B))


def lat_sum(B1, B2):
    n = len(B1)
    return NF.span_basis([L.col(B1, j) for j in range(n)] + [L.col(B2, j) for j in range(n)], n)


def lat_cap(B1, B2):
    return dual_basis(lat_sum(dual_basis(B1), dual_basis(B2)))


def contained_in(B1, B2):
    return L.contained(B1, B2)


def same(B1, B2):
    return L.same_lattice(B1, B2)


def is_int(M):
    return all(Fr(x).denominator == 1 for r in M for x in r)


def mat_int(M):
    assert is_int(M)
    return [[int(x) for x in r] for r in M]


def block_diag(blocks):
    n = sum(len(b) for b in blocks)
    out = [[Fr(0)] * n for _ in range(n)]
    o = 0
    for b in blocks:
        for i in range(len(b)):
            for j in range(len(b)):
                out[o + i][o + j] = Fr(b[i][j])
        o += len(b)
    return out


def type_blocks(Ttype):
    out = []
    for f in Ttype:
        if out and out[-1][0] == f:
            out[-1][1] += 1
        else:
            out.append([f, 1])
    return [(f, d) for f, d in out]


def class_tuples(Ttype):
    blocks = type_blocks(Ttype)
    lists = [list(range(len(field_data(f).reps))) for f, _ in blocks]
    tuples = [[]]
    for lst in lists:
        tuples = [t + [c] for t in tuples for c in lst]
    return [tuple(t) for t in tuples]


def row_name(Ttype, ctuple):
    return " * ".join(T.fac_name(f) for f in Ttype) + " | classes " + ",".join(map(str, ctuple))


class Row:
    def __init__(self, Ttype, ctuple):
        self.Ttype = Ttype
        self.ctuple = ctuple
        self.blocks = type_blocks(Ttype)
        self.fds = [field_data(f) for f, _ in self.blocks]
        Lam_blocks, g_blocks, Q0_blocks = [], [], []
        self.block_ranges = []
        o = 0
        for (f, d), fd, c in zip(self.blocks, self.fds, ctuple):
            F = fd.F
            n = F.n
            if n == 1:
                O = [[Fr(1)]]
                Ia = [[Fr(1)]]
                comp = [[Fr(-T.fac_poly(f)[0])]]
                Q0 = [[Fr(1)]]
            else:
                O = fd.O
                Ia = fd.to_pow(fd.reps[c])
                comp = F.comp
                cols = NF.basis_cols([[Fr(int(i == j)) for j in range(n)] for i in range(n)])
                Q0 = [[F.trace(F.mul(a, F.conj(b))) for b in cols] for a in cols]
            for copy in range(d):
                Lam_blocks.append(O if copy < d - 1 else Ia)
                g_blocks.append([[x / 2 for x in r] for r in comp])
                Q0_blocks.append(Q0)
            self.block_ranges.append((o, o + n * d))
            o += n * d
        self.dim = o
        self.LamP = block_diag(Lam_blocks)
        self.gP = block_diag(g_blocks)
        self.Q0P = block_diag(Q0_blocks)
        Li = L.inv(self.LamP)
        self.g = L.mmul(Li, L.mmul(self.gP, self.LamP))
        self.gi = L.inv(self.g)
        self.beta = mat_int([[2 * x for x in r] for r in self.g])
        self.betap = mat_int([[2 * x for x in r] for r in self.gi])
        self.Q0 = L.mmul(L.tr(self.LamP), L.mmul(self.Q0P, self.LamP))
        assert L.mmul(L.tr(self.g), L.mmul(self.Q0, self.g)) == self.Q0
        self.OA_gens = []
        for bi, ((f, d), fd) in enumerate(zip(self.blocks, self.fds)):
            F = fd.F
            n = F.n
            Ocols = [[Fr(1)]] if n == 1 else fd.Ocols
            for w in Ocols:
                mw = [[Fr(1)]] if n == 1 else F.mulmat(w)
                bl = []
                for bj, ((f2, d2), fd2) in enumerate(zip(self.blocks, self.fds)):
                    for _ in range(d2):
                        if bj == bi:
                            bl.append(mw)
                        else:
                            bl.append([[Fr(0)] * fd2.F.n for _ in range(fd2.F.n)])
                MP = block_diag(bl)
                self.OA_gens.append(mat_int(L.mmul(Li, L.mmul(MP, self.LamP))))
        self.N, self.A_index = self.conductor_exponent()

    def conductor_exponent(self):
        def elem(xpow_list):
            out = []
            for fd, x in zip(self.fds, xpow_list):
                if fd.F.n == 1:
                    out.append(Fr(x[0]))
                else:
                    out.extend(NF.coords_in(fd.O, fd.Oi, x))
            return out

        def powers(which, e):
            res = []
            for fd in self.fds:
                F = fd.F
                b = F.beta if which == 0 else F.betap
                res.append(F.pow(b, e))
            return res

        m = sum(fd.F.n for fd in self.fds)

        def span_upto(E):
            vecs = [elem(powers(0, e)) for e in range(E + 1)] + [elem(powers(1, e)) for e in range(1, E + 1)]
            return NF.span_basis(vecs, m)

        A8 = span_upto(8)
        A12 = span_upto(12)
        assert same(A8, A12)
        Ai = L.inv(A8)
        N = 1
        for r in Ai:
            for x in r:
                d = Fr(x).denominator
                N = N * d // gcd(N, d)
        idx = abs(L.det(A8))
        return N, int(1 / idx) if idx < 1 else int(idx)

    def local_lattices(self, q, v):
        n = self.dim
        floor = [[q ** v * int(i == j) for j in range(n)] for i in range(n)]
        start = L.ident(n)
        seen = {NF.hnf_key(start): start}
        queue = [start]
        while queue:
            Lb = queue.pop()
            for Lp in NF.maximal_submodules(Lb, [self.beta, self.betap], q):
                if not L.contained(floor, Lp):
                    continue
                k = NF.hnf_key(Lp)
                if k not in seen:
                    seen[k] = Lp
                    queue.append(Lp)
        return list(seen.values())

    def enumerate_M(self):
        pf = NF.prime_factors(self.N)
        primes = sorted(set(pf) | {2})
        local = {}
        for q in primes:
            v = pf.get(q, 0)
            local[q] = self.local_lattices(q, v) if v > 0 else [L.ident(self.dim)]
        self.local_counts = {q: len(local[q]) for q in primes}
        combos = [[]]
        for q in primes:
            combos = [c + [(q, Lq)] for c in combos for Lq in local[q]]
        out = []
        n = self.dim
        for c in combos:
            gens = []
            for q, Lq in c:
                mq = self.N // (q ** pf.get(q, 0))
                gens.extend([[mq * Lq[r][j] for r in range(n)] for j in range(n)])
            out.append(L.lattice_cols(gens))
        return out

    def saturated(self, M):
        n = self.dim
        gens = []
        for G in self.OA_gens:
            GM = L.mmul(G, M)
            gens.extend([L.col(GM, j) for j in range(n)])
        S = L.lattice_cols([[int(x) for x in v] for v in gens])
        return abs(L.det(S)) == 1

    def index_g(self, M):
        gM = L.mmul(self.g, M)
        S = lat_sum(M, gM)
        return abs(L.det(M) / L.det(S))

    def compute_U(self):
        forms = invariant_forms(self.g)
        self.forms = forms
        auts, _ = L.automorphisms(L.ident(self.dim), self.Q0)
        U = []
        for a in auts:
            if all(L.mmul(L.tr(a), L.mmul(B, a)) == B for B in forms):
                U.append(mat_int(a))
        self.U = U
        self.aut_order = len(auts)
        Li = L.inv(self.LamP)
        info = []
        for a in U:
            aP = L.mmul(self.LamP, L.mmul(a, Li))
            kinds = []
            for lo, hi in self.block_ranges:
                for i in range(self.dim):
                    for j in range(self.dim):
                        if (lo <= i < hi) != (lo <= j < hi):
                            assert aP[i][j] == 0, "U element is not block diagonal"
                sub = [r[lo:hi] for r in aP[lo:hi]]
                gsub = [r[lo:hi] for r in self.gP[lo:hi]]
                gisub = L.inv(gsub)
                lin = L.mmul(sub, gsub) == L.mmul(gsub, sub)
                anti = L.mmul(sub, gsub) == L.mmul(gisub, sub)
                kinds.append("both" if lin and anti else "lin" if lin else "anti" if anti else "neither")
            info.append(kinds)
        self.U_kinds = info
        return U

    def decide(self, M):
        n = self.dim
        g, gi = self.g, self.gi
        gM = L.mmul(g, M)
        giM = L.mmul(gi, M)
        Kp = lat_cap(M, gM)
        K = lat_cap(M, giM)
        KeqKp = same(K, Kp)
        R, E, Cy = [], [], []
        for ui, a in enumerate(self.U):
            if not contained_in(L.mmul(a, M), M):
                continue
            if contained_in(L.mmul(a, K), Kp):
                R.append(ui)
            h = L.mmul(g, a)
            if contained_in(L.mmul(h, gM), M):
                E.append(ui)
            h2 = L.mmul(h, h)
            eye = L.ident(n)
            cyc_plus = all(h2[i][j] + h[i][j] + eye[i][j] == 0 for i in range(n) for j in range(n))
            cyc_minus = all(h2[i][j] - h[i][j] + eye[i][j] == 0 for i in range(n) for j in range(n))
            if (cyc_plus or cyc_minus) and contained_in(L.mmul(h, Kp), Kp):
                Cy.append((ui, "+" if cyc_plus else "-"))
        return {"KeqKp": KeqKp, "R": R, "E": E, "Cy": Cy, "K": K, "Kp": Kp}


def local_lattices_pruned(R, q, v):
    """Pruned local descent: children of an unsaturated lattice (O_A L != Lambda) are skipped."""
    n = R.dim
    floor = [[q ** v * int(i == j) for j in range(n)] for i in range(n)]
    start = L.ident(n)
    seen = {NF.hnf_key(start): start}
    queue = [start]
    while queue:
        Lb = queue.pop()
        if not R.saturated(Lb):
            continue
        for Lp in NF.maximal_submodules(Lb, [R.beta, R.betap], q):
            if not L.contained(floor, Lp):
                continue
            k = NF.hnf_key(Lp)
            if k not in seen:
                seen[k] = Lp
                queue.append(Lp)
    return list(seen.values())


def enumerate_prefiltered(R):
    pf = NF.prime_factors(R.N)
    primes = sorted(set(pf) | {2})
    local = {}
    counts = {}
    for q in primes:
        v = pf.get(q, 0)
        lst = local_lattices_pruned(R, q, v) if v > 0 else [L.ident(R.dim)]
        keep = [Lq for Lq in lst if R.saturated(Lq)]
        if q == 2:
            keep = [Lq for Lq in keep if R.index_g(Lq) == 2]
        local[q] = keep
        counts[q] = [len(lst), len(keep)]
    R.local_counts = {q: c[0] for q, c in counts.items()}
    R.local_kept = counts
    combos = [[]]
    for q in primes:
        combos = [c + [(q, Lq)] for c in combos for Lq in local[q]]
    n = R.dim
    out = []
    for c in combos:
        gens = []
        for q, Lq in c:
            mq = R.N // (q ** pf.get(q, 0))
            gens.extend([[mq * Lq[r][j] for r in range(n)] for j in range(n)])
        out.append(L.lattice_cols(gens))
    return out


def run_type_unpruned(Ttype):
    rows = []
    for ct in class_tuples(Ttype):
        R = Row(Ttype, ct)
        Ms = R.enumerate_M()
        R.compute_U()
        stats = {"enumerated": len(Ms), "saturated": 0, "index2": 0, "KneKp": 0, "no_conj": 0,
                 "exchange": 0, "cycle_only": 0, "neither": 0}
        for M in Ms:
            if not R.saturated(M):
                continue
            stats["saturated"] += 1
            if R.index_g(M) != 2:
                continue
            stats["index2"] += 1
            d = R.decide(M)
            if not d["KeqKp"]:
                stats["KneKp"] += 1
                if not d["R"]:
                    stats["no_conj"] += 1
            if d["E"]:
                stats["exchange"] += 1
            elif d["Cy"]:
                stats["cycle_only"] += 1
            else:
                stats["neither"] += 1
        rows.append({"row": row_name(Ttype, ct), "stats": stats})
    return rows
