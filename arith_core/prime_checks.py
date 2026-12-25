"""Prime-index rotation bounds, p >= 7 family, 133 flag-cover audit, and det-400 audit.

Self-contained standard-library exact integer/rational routines (no sys.path hacks, no lab paths).
Derived from the prior internal prime-boundary verification scripts (MIT license).
"""
import json
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


# ------------------------------------------------------------------ exact tuple linear algebra
def tr(A):
    return tuple(zip(*A))


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def op(A, x):
    return tuple(dot(r, x) for r in A)


def row(x, A):
    return op(tr(A), x)


def mul(A, B):
    return tr(tuple(op(A, x) for x in tr(B)))


def diag(a):
    return tuple(tuple(v * int(i == j) for j in range(len(a))) for i, v in enumerate(a))


def eye(n):
    return diag([1] * n)


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(a, s):
    return tuple(tuple(x * s for x in v) for v in a)


def gram(G, B):
    return mul(tr(B), mul(G, B))


def mod(a, p=2):
    return tuple(x % p for x in a)


def append(G, w, n):
    return tuple(r + (z,) for r, z in zip(G, w)) + (tuple(w) + (n,),)


def level(a, p=2):
    n = len(a)
    j = next(i for i, b in enumerate(a) if b % p)
    d = pow(a[j], -1, p)
    g = list(eye(n))
    g[j] = tuple(((-a[i] * d) % p if i != j else p) for i in range(n))
    return tuple(g)


def vecs(p, n):
    for a in product(range(p), repeat=n):
        if next((i for i in a if i), 0) == 1:
            yield a


def det(M):
    if not M:
        return 1
    return sum((-1) ** j * x * det(tuple(r[:j] + r[j + 1:] for r in M[1:])) for j, x in enumerate(M[0]) if x)


def adj(M):
    n = len(M)
    return tuple(
        tuple((-1) ** (i + j) * det(tuple(r[:i] + r[i + 1:] for k, r in enumerate(M) if k != j)) for j in range(n))
        for i in range(n)
    )


def divide(A, d):
    assert all(x % d == 0 for r in A for x in r)
    return tuple(tuple(x // d for x in r) for r in A)


def ldl(G):
    n = len(G)
    r = [[F(x) for x in a] for a in G]
    for i in range(n):
        a = r[i][i]
        assert a > 0
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                r[j][k] -= r[i][j] * r[i][k] / a
        for j in range(i + 1, n):
            r[i][j] /= a
    return r


def sphere(G, norm):
    R = ldl(G)
    n = len(G)
    x = [0] * n

    def visit(k, left):
        if k < 0:
            yield norm - int(left), tuple(x)
            return
        s = dot(R[k][k + 1:], x[k + 1:]) or F(0)
        z = left / R[k][k]
        a, b = s.numerator, s.denominator
        u = isqrt(z.numerator * b * b // z.denominator)
        for t in range(-((u + a) // b), (u - a) // b + 1):
            x[k] = t
            yield from visit(k - 1, left - R[k][k] * (s + t) ** 2)

    yield from visit(n - 1, F(norm))


def maps(G, H):
    assert det(G) == det(H) > 0
    n = len(G)
    D = [H[i][i] for i in range(n)]
    pool = {q: [] for q in D}
    for e, x in sphere(G, max(D)):
        if e in pool:
            pool[e].append((x, op(G, x)))
    order = sorted(range(n), key=lambda i: len(pool[D[i]]))
    f = {}

    def find():
        if len(f) == n:
            m = tr(tuple(f[i] for i in range(n)))
            assert abs(det(m)) == 1 and gram(G, m) == H
            yield m
            return
        i = order[len(f)]
        for x, y in pool[D[i]]:
            if all(dot(u, y) == H[i][j] for j, u in f.items()):
                f[i] = x
                yield from find()
                del f[i]

    yield from find()


def aut(G):
    return list(maps(G, G))


def freeze(x):
    return tuple(map(freeze, x)) if isinstance(x, list) else x


# ------------------------------------------------------------------ binary & ternary rotations (primes 2,3,5,7+)
def rows_mod_p(A, p):
    start = None
    for v in A:
        i = next((x for x in v if x % p), 0)
        if i:
            w = mod(tuple(pow(i, -1, p) * x for x in v), p)
            if start and start != w:
                return None
            start = w
    return start


def make_large_prime(p):
    b = 1 if p * p % 5 == 1 else 3
    c = (4 * p * p + b * b - 25) // 20
    H = ((10, b), (b, 2 * c))
    U = (((5 - b) // 2, -c), (5, (5 + b) // 2))
    assert c >= 9 and det(H) == 4 * p * p - 25 and det(U) == p * p and gram(H, U) == scale(H, p * p)
    l = rows_mod_p(U, p)
    r = rows_mod_p(adj(U), p)
    assert l and r and l != r
    return [p, b, c, H, U, l, r]


def rotations(p, include_endpoints=True):
    t_lo = 1 - 2 * p if include_endpoints else 2 - 2 * p
    t_hi = 2 * p if include_endpoints else 2 * p - 1
    for t in range(t_lo, t_hi):
        D = 4 * p * p - t * t
        for f in range(1, isqrt(D // 3) + 1):
            if D % (f * f):
                continue
            d = D // (f * f)
            for a in range(1, isqrt(d // 3) + 1):
                for b in range(a + 1):
                    c, z = divmod(b * b + d, 4 * a)
                    if z or c < a or gcd(a, b, c) != 1:
                        continue
                    A = (((t - b * f) // 2, -c * f), (a * f, (t + b * f) // 2))
                    J = divide(((2 * a, b), (b, 2 * c)), gcd(2, b))
                    assert gram(J, A) == scale(J, p * p) and det(A) == p * p
                    yield (t, f, a, b, c), A, J


def extend_rot(U, rho, delta, u):
    h = tuple(u * i - j for i, j in zip(rho, row(rho, U)))
    if any(mod(h, delta)):
        return None
    return tuple(v + (0,) for v in U) + (tuple(z // delta for z in h) + (u,),)


def ternary_forms(J, rho, d, cap):
    for m in range(1, isqrt(cap * d // det(J)) + 1):
        for j in range(1, cap * d // (det(J) * m * m) + 1):
            W = tuple(tuple(m * J[x][y] + j * rho[x] * rho[y] for y in range(2)) for x in range(2))
            if any(v % d for a in W for v in a):
                continue
            G = append(divide(W, d), tuple(j * v for v in rho), j * d)
            assert det(G) * d == m * m * j * det(J)
            yield m, j, G


def run_binary7():
    p = 7
    all_strict = [(v, A, J) for v, A, J in rotations(p) if 0 < v[3] < v[2] < v[4]]
    assert len(all_strict) == 3
    assert all(adj(A) == scale(A, -1) for v, A, J in all_strict if v[0] == 0)
    data = [(v, A, J) for v, A, J in all_strict if v[0]]
    assert sorted(v for v, _, _ in data) == [(-5, 1, 5, 3, 9), (5, 1, 5, 3, 9)]
    H = make_large_prime(p)
    for _, A, J in data:
        assert J == H[3] and det(J) == 171 and {rows_mod_p(A, p), rows_mod_p(adj(A), p)} == set(H[-2:])
        assert set(aut(J)) == {eye(2), scale(eye(2), -1)}
    return {"strict_interior": len(all_strict), "nonzero_trace": len(data), "det": 171}


def run_primes(witness_dir, include_endpoints=True):
    witness_dir = Path(witness_dir)

    def test_p(p):
        rr, tern, fail, all_forms, summary = [], [], [], [], Counter()
        for abc, A, J in rotations(p, include_endpoints=include_endpoints):
            t, f, a, b, c = abc
            group = aut(J)
            inv = next((V for V in group if mul(A, V) == mul(V, adj(A))), None)
            assert inv and (b == 0 or b == a or a == c)
            rr.append([abc, A, J, inv])
            for d in range(1, 2 * p - t + 1):
                if (2 * p - t) % d:
                    continue
                for rho in product(range(d), repeat=2):
                    if gcd(d, *rho) != 1:
                        continue
                    U = extend_rot(A, rho, d, p)
                    V = extend_rot(adj(A), rho, d, p)
                    if not U:
                        continue
                    assert V and mul(U, V) == scale(eye(3), p * p)
                    summary["models"] += 1
                    l = rows_mod_p(U, p)
                    r = rows_mod_p(V, p)
                    if not l or not r:
                        continue
                    key = [abc, d, rho, J, U, V, l, r]
                    summary["neighbors"] += 1
                    if l == r:
                        summary["same_kernel"] += 1
                    H = next(
                        (
                            Z
                            for Y in group
                            if (Z := extend_rot(Y, rho, d, 1))
                            and mod(row(r, Z), p) in [mod(tuple(i * x for x in l), p) for i in range(1, p)]
                        ),
                        None,
                    )
                    if H:
                        assert abs(det(H)) == 1
                        tern.append(key + [H])
                    else:
                        fail.append(key)
                        for m, j, G in ternary_forms(J, rho, d, 99):
                            assert gram(G, U) == scale(G, p * p)
                            Fmat = aut(G)
                            tie = next((W for W in Fmat if rows_mod_p((row(r, W),), p) == l), None)
                            all_forms.append([det(G), key, m, j, G, len(Fmat), tie])
        return dict(binary=rr, counts=summary, ternary_positive=tern, ternary_open=fail, integral99=all_forms)

    d = {p: test_p(p) for p in (2, 3, 5)}
    assert all(not d[p]["ternary_open"] for p in (2, 3))
    large = [make_large_prime(p) for p in range(7, 10001) if all(p % k for k in range(2, isqrt(p) + 1))]
    d["large"] = {"count": len(large), "first": large[:4], "last": large[-1]}
    w99 = json.loads((witness_dir / "rank3_index5_det99_witness.json").read_bytes())
    B = tuple(map(tuple, w99["G"]))
    i, j = map(tuple, w99["rows"])
    joins = []
    for detG, key, m, u, G, _, tie in d[5]["integral99"]:
        if tie:
            continue
        l, r = key[-2:]
        assert detG == 99
        X = next(Z for Z in maps(B, G) if {rows_mod_p((row(w, Z),), 5) for w in (i, j)} == {l, r})
        joins.append([key, m, u, X])
    assert len(joins) == 4
    d["joins"] = joins
    return json.loads(json.dumps({str(k): v for k, v in d.items()}, sort_keys=True))


# ------------------------------------------------------------------ rank-5 signed parents (det 400)
def hform(e, p, q, a, b):
    if e:
        return ((2 * p, -p, a, b), (-p, 2 * p, -a - b, a), (a, -a - b, 2 * q, -q), (b, a, -q, 2 * q))
    return ((2 * p, 0, a, b), (0, 2 * p, -b, a), (a, -b, 2 * q, 0), (b, a, 0, 2 * q))


def reduce_list(e, delta, cap):
    limit = isqrt(4 * cap * delta ** 3)
    for p in range(1, isqrt(limit // 2) + 1):
        for a, b in product(range(-2 * p, 2 * p + 1), repeat=2):
            f = a * a + e * a * b + b * b
            if (e and f > p * p) or (not e and max(abs(a), abs(b)) > p):
                continue
            for q in range(p, (limit + f) // ((4 - e) * p) + 1):
                j = (4 - e) * p * q - f
                assert j >= 2 * p * p
                yield p, q, a, b, j


def motion(e, delta, rho):
    A = ((0, -1, 0, 0), (1, -e, 0, 0), (0, 0, 0, -1), (0, 0, 1, -e))
    h = tuple(x - y for x, y in zip(rho, row(rho, A)))
    assert not any(mod(h, delta))
    return tuple(r + (0,) for r in A) + (tuple(z // delta for z in h) + (1,),)


def models(delta):
    e = delta % 2
    for a, b in product(range(delta), repeat=2):
        if delta > 1 and not a and not b:
            continue
        rho = (a, a, b, b)
        g = motion(e, delta, rho)
        gi = adj(g)
        assert det(g) == 1
        marks = {}
        for l in vecs(2, 5):
            f = mod(row(l, gi))
            m = mod(row(l, g))
            if f == l or f == m:
                continue
            r = mod(plus(l, f))
            if m == r:
                continue
            assert l[-1] and not r[-1]
            if delta == 2:
                assert r[:-1] != rho
            marks.setdefault(r, []).append((l, f))
        yield rho, g, marks


def gram2(M, delta, rho, t):
    W = tuple(tuple(M[i][j] + 2 * t * rho[i] * rho[j] for j in range(4)) for i in range(4))
    if any(x % delta for r in W for x in r) or any(W[i][i] % (2 * delta) for i in range(4)):
        return None
    return append(divide(W, delta), tuple(2 * t * v for v in rho), 2 * t * delta)


def cases(cap):
    for delta in (1, 2, 3):
        e = delta % 2
        modlist = list(models(delta))
        for p, q, a, b, j in reduce_list(e, delta, cap):
            M = hform(e, p, q, a, b)
            top = 4 * cap * delta ** 3 // (j * j)
            for rho, g, marks in modlist:
                for z in range(1, min(top, delta) + 1):
                    H = gram2(M, delta, rho, z)
                    if not H:
                        continue
                    for r, labels in marks.items():
                        if any(x % 2 for row0 in gram(H, level(r)) for x in row0):
                            continue
                        for t in range(z, top + 1, delta):
                            d, rem = divmod(t * j * j, 4 * delta ** 3)
                            assert not rem and d <= cap
                            for l, _ in labels:
                                yield (delta, p, q, a, b, rho[0], rho[2], t, l), d


def unpack(k):
    delta, p, q, a, b, x, y, t, l = k
    e = delta % 2
    rho = (x, x, y, y)
    g = motion(e, delta, rho)
    f = mod(row(l, adj(g)))
    r = mod(plus(l, f))
    G = gram2(hform(e, p, q, a, b), delta, rho, t)
    assert gram(G, g) == G and not any(x % 2 for v in gram(G, level(r)) for x in v)
    return G, g, l, f, r


# ------------------------------------------------------------------ 133 flag cover (rank 4, p = 3)
def dotq(G, v):
    return dot(op(G, v), v)


def extend_flag(H, cap, n):
    k = len(H)
    d = [1]
    Y = [()]
    for l in range(1, k + 1):
        W = tuple(a[:l] for a in H[:l])
        d.append(det(W))
        Y.append(adj(W))
    D = d[-1]
    m = n - k
    h = m * (m - 1) // 2
    limit = cap * D ** (m - 1) * 4 ** h // 3 ** h
    hi = 1
    while hi ** m <= limit:
        hi *= 2
    lo = hi // 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** m <= limit:
            lo = mid
        else:
            hi = mid
    bottom = 1 if not k else (3 * D * D + 4 * d[-2] - 1) // (4 * d[-2])
    if bottom > lo:
        return

    def vectors(a):
        i = len(a)
        if i == k:
            yield a
            return
        R = dot(Y[i + 1][-1][:-1], a)
        for x in range(-((d[i + 1] + 2 * R) // (2 * d[i])), (d[i + 1] - 1 - 2 * R) // (2 * d[i]) + 1):
            yield from vectors(a + (x,))

    for u in vectors(()):
        cut = dotq(Y[-1], u)
        lb = (bottom + cut + D - 1) // D
        ub = (lo + cut) // D
        if lb > ub:
            continue
        for i in range(k):
            r = op(Y[i], u[:i])
            t = dot(u[:i], r)
            lb = max(lb, (d[i + 1] + t + d[i] - 1) // d[i])
            for j in range(i, k):
                q = H[j][:i]
                b = abs(d[i] * u[j] - dot(q, r))
                C = d[i + 1] + t + 2 * b + dotq(Y[i], q) - H[j][j] * d[i]
                lb = max(lb, (C + d[i] - 1) // d[i])
            if lb > ub:
                break
        for z in range(lb, ub + 1):
            yield append(H, u, z)


def cover_flags(n, cap):
    L = [()]
    for _ in range(n):
        L = [G for H in L for G in extend_flag(H, cap, n)]
    return L


def normal_mod_p(x, p):
    c = next(v for v in x if v % p)
    return mod(tuple(pow(c, -1, p) * v for v in x), p)


def reduce_lll_tuple(G):
    n = len(G)
    U = eye(n)
    i = 1
    while i < n:
        H = gram(G, U)
        r = ldl(H)
        for j in reversed(range(i)):
            t = round(r[j][i])
            if t:
                U = tuple(tuple(v - t * w[j] if k == i else v for k, v in enumerate(w)) for w in U)
                H = gram(G, U)
                r = ldl(H)
        if r[i][i] >= (F(3, 4) - r[i - 1][i] ** 2) * r[i - 1][i - 1]:
            i += 1
        else:
            U = tuple(w[:i - 1] + (w[i], w[i - 1]) + w[i + 1:] for w in U)
            i = max(i - 1, 1)
    assert abs(det(U)) == 1 and H == gram(G, U)
    return H


def verify_tri(data, witness_dir):
    n, p, cap = data["n"], data["p"], data["cap"]
    assert (n, p, cap) == (4, 3, 133)
    H = cover_flags(n, cap)
    rows = freeze(data["classes"])
    assignments = freeze(data["assignments"])
    assert len(H) == len(assignments), "flag cover assignment count mismatch"
    seen = set()
    for X, (i, Y) in zip(H, assignments):
        assert abs(det(Y)) == 1 and gram(rows[i][0], Y) == X
        seen.add(i)
    assert seen == set(range(len(rows)))
    q = Counter()
    ties = []
    ref = json.loads((Path(witness_dir) / "sharp_three.json").read_bytes())

    @lru_cache(None)
    def short_sig(G, marks, norm_cap):
        out = [0] * len(marks)
        cache = {}
        for e, v in sphere(G, norm_cap):
            if not e or next(y for y in v if y) < 0:
                continue
            w = mod(v, p)
            if w not in cache:
                cache[w] = [idx for idx, l in enumerate(marks) if dot(w, l) % p == 0]
            for idx in cache[w]:
                out[idx] += 1 << (20 * e)
        return out

    for i, (G, _, U) in enumerate(rows):
        assert all(abs(det(w)) == 1 and gram(G, w) == G for w in U)
        pending = set(vecs(p, n))
        marks = []
        while pending:
            l = min(pending)
            pending.remove(l)
            marks.append(l)
            orbit = [l]
            for t in orbit:
                for w in U:
                    a = normal_mod_p(row(t, w), p)
                    if a in pending:
                        orbit.append(a)
                        pending.remove(a)
        q["marks"] += len(marks)
        pairs = [(a, b) for a in range(len(marks)) for b in range(a)]
        q["tested_pairs"] += len(pairs)
        for k in (8, 24):
            if not pairs:
                break
            profile = short_sig(G, tuple(marks), k)
            short_sig.cache_clear()
            pairs = [(a, b) for a, b in pairs if profile[a] == profile[b]]
            q["after_" + str(k)] += len(pairs)
        reduced = {}
        for a, b in pairs:
            A, B = marks[a], marks[b]
            for x in (A, B):
                if x not in reduced:
                    reduced[x] = reduce_lll_tuple(gram(G, level(x, p)))
            if next(maps(reduced[A], reduced[B]), None) is None:
                continue
            ties.append((i, A, B, det(G)))
            assert G == freeze(ref["G"]) and {A, B} == {tuple(ref["a"]), tuple(ref["b"])}
            assert set(aut(G)) == {eye(n), scale(eye(n), -1)}
            assert gram(G, freeze(ref["A"])) == gram(G, mul(freeze(ref["B"]), freeze(ref["U"])))
            assert abs(det(freeze(ref["U"]))) == 1
            for z, Z in (("a", "A"), ("b", "B")):
                assert abs(det(freeze(ref[Z]))) == p and not any(mod(row(ref[z], freeze(ref[Z])), p))
    assert len(ties) == 1
    return json.loads(json.dumps({"counts": dict(q), "flags": len(H), "representatives": len(rows), "survivor": ties}, sort_keys=True))


def label_from_parent(G, l, r):
    B = level(r)
    A = divide(gram(G, B), 2)
    a = mod(op(adj(B), eye(5)[r.index(1)]))
    b = mod(row(l, B))
    assert any(a) and any(b) and dot(a, b) % 2 == 0
    return A, a, b


def biject_marked(A, B):
    G, a, b = A
    H, c, d = B
    return next((m for m in maps(H, G) if mod(op(m, a)) == c and mod(row(d, m)) == b), None)


def verify_five(s, witness_dir):
    assert s["cap"] == 400 and not s["alternate"]
    table = {freeze(k): freeze(m) for k, m in s["exchanges"]}
    uncovered = {freeze(k) for k, _, _ in s["no_forward"]}
    assert len(uncovered) == len(s["no_forward"]) and len(table) == len(s["exchanges"])
    seen, other, ranks, verified, witness, reps = set(), set(), Counter(), set(), [], []
    for k, d in cases(s["cap"]):
        assert k not in seen
        seen.add(k)
        h = k[:7] + k[-1:]
        G, g, l, f, r = unpack(k)
        assert mod(row(f, g)) == l and mod(row(l, g)) not in (l, f, r)
        assert det(G) == 8 * d
        if h in table:
            U = table[h]
            assert abs(det(U)) == 1 and gram(G, U) == G
            assert mod(row(l, U)) == f and mod(row(f, U)) == l
            verified.add(h)
            ranks[k[0], ("below" if d < 400 else "at")] += 1
            continue
        assert k in uncovered
        other.add(k)
        assert d == 400
        c = gram(G, level(l))
        assert set(aut(c)) == {eye(5), scale(eye(5), -1)}
        L = label_from_parent(G, l, r)
        assert det(L[0]) == 400
        for i, rep in enumerate(reps):
            X = biject_marked(L, rep)
            if X is not None:
                break
        else:
            i = len(reps)
            reps.append(L)
            X = eye(5)
        witness.append(dict(key=k, rep=i, change_to_rep=X))
    assert verified == set(table) and other == uncovered
    refs = {}
    for fname in ("rank5_parent400_a.json", "rank5_parent400_b.json"):
        X = json.loads((Path(witness_dir) / fname).read_bytes())
        L = tuple(freeze(X[n]) for n in ("G", "a", "b"))
        u = [(i, mat) for i, z in enumerate(reps) if (mat := biject_marked(L, z))]
        assert len(u) == 1
        refs[fname] = u[0]
    assert len(other) == 64 and len(reps) == 1 and len(refs) == 2
    return json.loads(
        json.dumps(
            {
                "total": len(seen),
                "checked_matrices": len(verified),
                "resolved": {str(k): v for k, v in sorted(ranks.items())},
                "L3": witness,
                "marked_representatives": reps,
                "joins": refs,
            },
            sort_keys=True,
        )
    )


def run_all_witnesses(witness_dir):
    wd = Path(witness_dir)
    b7 = run_binary7()
    primes_got = run_primes(wd)
    primes_ref = json.loads((wd / "prime_tables.json").read_bytes())
    assert primes_got == primes_ref, "prime tables differ from bundled reference"
    tri_in = json.loads((wd / "tri_cover.json").read_bytes())
    tri_got = verify_tri(tri_in, wd)
    tri_ref = json.loads((wd / "tri_verified.json").read_bytes())
    assert tri_got == tri_ref, "flag-cover verification differs from bundled reference"
    five_in = json.loads((wd / "five_small.json").read_bytes())
    five_got = verify_five(five_in, wd)
    five_ref = json.loads((wd / "five_verified.json").read_bytes())
    assert five_got == five_ref, "det-400 verification differs from bundled reference"
    return {
        "binary7": b7,
        "primes_counts": {p: dict(primes_got[p]["counts"]) for p in ("2", "3", "5")},
        "large_primes_checked": primes_got["large"]["count"],
        "tri_counts": tri_got["counts"],
        "five_total": five_got["total"],
        "five_exchanges": five_got["checked_matrices"],
        "five_residuals_det400": len(five_got["L3"]),
        "five_marked_reps": len(five_got["marked_representatives"]),
    }
