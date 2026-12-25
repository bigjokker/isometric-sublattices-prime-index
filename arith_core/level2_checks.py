"""Level 2 Eisenstein minimum (1156) and odd-parent minimum (2116) censuses.

Self-contained exact integer/rational routines (no sys.path hacks, no lab paths).
Derived from the prior internal Level 2 verification scripts (MIT license).
"""
import json
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
from . import prime_checks as P

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")

O_EIS = ((0, -1, 0, 0), (1, -1, 0, 0), (0, 0, 0, -1), (0, 0, 1, -1))


def _minor(M, i, j):
    return tuple(tuple(x for h, x in enumerate(r) if h != j) for k, r in enumerate(M) if k != i)


def _det(M):
    if not M:
        return 1
    return sum((-1) ** j * x * _det(_minor(M, 0, j)) for j, x in enumerate(M[0]))


def _bil(g, u, v):
    return sum(a * sum(b * c for b, c in zip(row, v)) for a, row in zip(u, g))


def _vectors_half(M, N):
    k = len(M)
    assert k and all(_det(tuple(r[:i] for r in M[:i])) > 0 for i in range(1, k + 1)), M
    b = [isqrt(N * _det(_minor(M, i, i)) // _det(M)) for i in range(k)]
    a = M[0][0]
    for tail in product(*(range(-v, v + 1) for v in b[1:])):
        if next((x for x in tail if x), 1) < 0:
            continue
        w = (0,) + tail
        c = _bil(M, w, w)
        y = sum(i * j for i, j in zip(M[0], w))
        z = y * y - a * (c - N)
        if z < 0:
            continue
        u = isqrt(z)
        for x in range(-((u + y) // a), (u - y) // a + 1):
            if x <= 0 and not any(tail):
                continue
            yield (x,) + tail


def _apply(U, x):
    return tuple(sum(a * b for a, b in zip(r, x)) for r in U)


def _bit(x):
    return tuple(b % 2 for b in x)


def _congr(G, U):
    cols = list(zip(*U))
    return tuple(tuple(_bil(G, x, y) for x in cols) for y in cols)


def _maps_l2(G, H):
    assert _det(G) == _det(H) > 0
    diag = [H[i][i] for i in range(4)]
    choices = {a: [] for a in diag}
    for x in _vectors_half(G, max(choices)):
        n = _bil(G, x, x)
        if n in choices:
            choices[n].extend([x, tuple(-t for t in x)])

    def visit(C):
        i = len(C)
        if i == 4:
            U = tuple(zip(*C))
            assert abs(_det(U)) == 1 and _congr(G, U) == H
            yield U
        else:
            for x in choices[diag[i]]:
                if all(_bil(G, x, y) == H[i][j] for j, y in enumerate(C)):
                    yield from visit(C + [x])

    yield from visit([])


def _swap(group, x, y):
    x, y = _bit(x), _bit(y)
    return next((u for u in group if _bit(_apply(u, x)) == y and _bit(_apply(u, y)) == x), None)


def _build_eis(p, q, c, d):
    return ((2 * p, -p, c, d), (-p, 2 * p, -c - d, c), (c, -c - d, 2 * q, -q), (d, c, -q, 2 * q))


def _lines():
    lines = set()
    for v in product(range(2), repeat=4):
        if any(v):
            z = _bit(_apply(O_EIS, v))
            lines.add(tuple(sorted((v, z, _bit(_apply(O_EIS, z))))))
    assert len(lines) == 5 and len(set(sum(lines, ()))) == 15
    return sorted(lines)


def minimum_census(bound=34):
    lines = _lines()
    total = Counter()
    rows = []
    for p in range(1, isqrt(bound) + 1):
        for c, d in product(range(-2 * p, 2 * p + 1), repeat=2):
            z = c * c + c * d + d * d
            if z > p * p:
                continue
            for q in range(p, (2 * bound + z) // (3 * p) + 1):
                n = 3 * p * q - z
                if n % 2 == 0:
                    G = _build_eis(p, q, c, d)
                    assert _det(G) == n * n and n >= 2
                    m = n // 2
                    total["reduced"] += 1
                    assert _congr(G, O_EIS) == G and abs(_det(O_EIS)) == 1
                    valid = []
                    for L in lines:
                        total["incidences"] += 1
                        if all(not any(_bit(_apply(G, x))) and _bil(G, x, x) % 4 == 0 for x in L):
                            valid.append(L)
                    if not valid:
                        continue
                    aut = list(_maps_l2(G, G))
                    assert O_EIS in aut
                    for L in valid:
                        U = _swap(aut, *L[:2])
                        total["integral"] += 1
                        if U is None:
                            total["no_swap"] += 1
                            assert m == bound
                            assert all(_swap(aut, L[i], L[j]) is None for i in range(3) for j in range(i))
                        else:
                            total["swaps"] += 1
                        rows.append(dict(root=m, params=(p, q, c, d), line=L, order=len(aut), swap=U))
    assert total["no_swap"] > 0

    def control(G, a, b):
        j = b.index(1)
        Z = tuple(tuple((2 if k == j else b[k]) if i == j else int(i == k) for k in range(4)) for i in range(4))

        def lift(x):
            u = list(x)
            u[j] = (x[j] - sum(x[i] * b[i] for i in range(4) if i != j)) // 2
            assert _apply(Z, u) == x
            return _bit(u)

        x = lift(a)
        y = lift(tuple(t + 2 * int(i == j) for i, t in enumerate(a)))
        K = _congr(G, Z)
        aut = list(_maps_l2(K, K))
        good = [u for u in aut if _bit(_apply(u, x)) == y]
        T = next(
            u
            for u in good
            if all(
                _apply(u, _apply(u, e)) == tuple(-s - t for s, t in zip(e, _apply(u, e)))
                for e in tuple(tuple(int(i == r) for i in range(4)) for r in range(4))
            )
        )
        assert T and _swap(aut, x, y) is None and _det(K) == 4 * _det(G)
        return dict(G=G, a=a, b=b, det=_det(G), K=K, x=x, y=y, order=len(aut), rot=T, forward=len(good), parent_order=len(list(_maps_l2(G, G))))

    small = control(((4, -2, 1, -2), (-2, 8, 2, -2), (1, 2, 6, -4), (-2, -2, -4, 12)), (0, 1, 0, 1), (1, 0, 1, 0))
    old = control(((12, 12, -4, -1), (12, 16, -6, 2), (-4, -6, 28, -14), (-1, 2, -14, 28)), (0, 1, 0, 0), (1, 0, 0, 0))
    links = []
    for i, r in enumerate(rows):
        if r["swap"]:
            continue
        target = sorted((small["x"], small["y"], _bit(tuple(x + y for x, y in zip(small["x"], small["y"])))))
        U = next(u for u in _maps_l2(small["K"], _build_eis(*r["params"])) if sorted(_bit(_apply(u, x)) for x in r["line"]) == target)
        links.append((i, U))
    return json.loads(json.dumps(dict(totals=dict(total), rows=rows, controls=[small, old], joins=links), sort_keys=True))


def odd_census(bound=85):
    lines = _lines()
    data = []
    tot = Counter()
    live = []
    m0 = None
    for p in range(1, isqrt(bound) + 1):
        for q in range(p, (p * p + 2 * bound) // (3 * p) + 1):
            for c, d in product(range(-2 * p, 2 * p + 1), repeat=2):
                z = c * c + c * d + d * d
                if z > p * p or (3 * p * q - z) % 2:
                    continue
                m = (3 * p * q - z) // 2
                if m > bound:
                    continue
                M = _build_eis(p, q, c, d)
                tot["presentations"] += 1
                for l in lines:
                    if any(any(P.mod(P.op(M, x))) or P.dot(x, P.op(M, x)) % 8 != 4 for x in l):
                        continue
                    data.append((m, (p, q, c, d), l, M))
    log = []
    for m, t, l, G in sorted(data):
        if m0 and m > m0:
            break
        S = P.aut(G)
        x, y, _ = l
        u = next((U for U in S if P.mod(P.op(U, x)) == y and P.mod(P.op(U, y)) == x), None)
        log.append(dict(m=m, params=t, line=l, order=len(S), swap=u))
        if not u:
            m0 = m
            live.append((t, G, l))
    assert m0
    seen = []
    joins = []
    for _, G, l in live:
        hit = None
        for j, (H, y) in enumerate(seen):
            u = next((U for U in P.maps(H, G) if sorted(P.mod(P.op(U, x)) for x in l) == list(y)), None)
            if u:
                hit = (j, u)
                break
        if not hit:
            hit = (len(seen), P.eye(4))
            seen.append((G, l))
        joins.append(hit)
    return json.loads(json.dumps(dict(bound=bound, minimum=m0, rows=log, representatives=seen, joins=joins), sort_keys=True))


def run_all(witness_dir):
    wd = Path(witness_dir)
    m_got = minimum_census(34)
    m_ref = json.loads((wd / "level2_minimum.json").read_bytes())
    assert m_got == m_ref, "Level 2 minimum census differs from bundled reference"
    o_got = odd_census(85)
    o_ref = json.loads((wd / "level2_odd.json").read_bytes())
    assert o_got == o_ref, "Level 2 odd census differs from bundled reference"
    t = m_got["totals"]
    assert (t["reduced"], t["integral"], t["swaps"], t["no_swap"]) == (391, 703, 691, 12) and len(m_got["joins"]) == 12
    assert o_got["minimum"] == 46 and len(o_got["representatives"]) == 1
    return {
        "minimum_totals": t,
        "minimum_joins": len(m_got["joins"]),
        "odd_minimum": o_got["minimum"],
        "odd_incidences_tested": len(o_got["rows"]),
        "odd_no_swap": sum(1 for r in o_got["rows"] if r["swap"] is None),
        "odd_representatives": len(o_got["representatives"]),
    }
