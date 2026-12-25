"""Short-vector proof for the rank-five family, Section 'Rank five and beyond'.

The finite part is entirely in the coordinates of S. For h > 38/3 the
short-vector span in the last check is intrinsic. See the paper for the
argument transferring h=13 to the whole remaining interval.
"""
from itertools import product
from math import isqrt

C = (0, 1, 0, 1, 0)
P = (1, 1, 1, 1, 0)
F = (1, 0, 1, 0, 0)
T = ((0, -1, 0, 0, 0), (1, -1, 0, 0, 0), (0, 0, 0, -1, 0),
     (0, 0, 1, -1, 1), (0, 0, 0, 0, 1))
COUNTS = ((37, 37), (22, 23), (15, 14), (15, 14), (11, 12), (11, 12),
          (9, 8), (9, 8), (9, 8), (10, 9), (10, 9))


def gram(h):
    return ((4, -2, 1, 1, 0), (-2, 4, -2, 1, -1), (1, -2, 8, -4, 4),
            (1, 1, -4, 8, -4), (0, -1, 4, -4, h))


def minor(a, i, j):
    return tuple(r[:j] + r[j+1:] for r in a[:i] + a[i+1:])


def det(a):
    if not a:
        return 1
    return sum((-1)**j * v * det(minor(a, 0, j))
               for j, v in enumerate(a[0]) if v)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def apply(a, x):
    return tuple(dot(r, x) for r in a)


def spans(vectors):
    rows = list(vectors)
    for j in range(5):
        pivot = next((r for r in rows if r[j]), None)
        if pivot is None:
            return False
        rows.remove(pivot)
        rows = [tuple(pivot[j]*a - r[j]*b for a, b in zip(r, pivot))
                for r in rows]
    return True


def pairs(b, radius):
    # Cauchy-Schwarz against the dual coordinate vectors.
    d = det(b)
    bounds = [isqrt(radius * det(minor(b, i, i)) // d) for i in range(5)]
    for x in product(*(range(-n, n+1) for n in bounds)):
        if x <= tuple(-i for i in x):
            continue
        y = apply(b, x)
        n = dot(x, y)
        if n <= radius:
            yield n, x, y


def check_lines(table, parity):
    points = [(n, x, y) for n, x, y in table if dot(x, parity) % 2 == 0]
    labels = {(n, tuple(sorted((m, abs(dot(x, t))) for m, z, t in points if z != x)))
              for n, x, _ in points}
    if len(labels) != len(points) or not spans(x for _, x, _ in points):
        raise ValueError("missing span or nonunique short-vector signature")
    # Once one pair has a chosen sign, any neighbour must use the same sign.
    stack = [0]
    reached = {0}
    while stack:
        x = points[stack.pop()][1]
        for i, (_, _, y) in enumerate(points):
            if i not in reached and dot(x, y):
                stack.append(i)
                reached.add(i)
    if len(reached) != len(points):
        raise ValueError("non-orthogonality graph disconnected")
    return len(points)


def verify():
    unit = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))
    images = tuple(apply(T, x) for x in unit)
    if (tuple(apply(T, apply(T, x)) for x in images) != unit
            or tuple(dot(F, x) % 2 for x in images) != C
            or dot(C, images[-1]) % 2 != 1):
        raise ValueError("transport or moved intersection")
    counts = []
    for h in range(3, 14):
        b = gram(h)
        if (any(det(tuple(row[:i] for row in b[:i])) <= 0 for i in range(1, 6))
                or det(b) != 147*(3*h-8)
                or tuple(tuple(dot(x, apply(b, y)) for y in images) for x in images) != b):
            raise ValueError("Gram matrix or transport")
        table = list(pairs(b, max(h, 10)))
        counts.append(tuple(check_lines(table, parity) for parity in (C, P)))
    if tuple(counts) != COUNTS:
        raise ValueError("pair counts")
    # Explicit low-norm frames in W, tested at h=13. A is the upper block.
    b = gram(13)
    if 3*det(b) != (3*13-8)*det(minor(b, 4, 4)):
        raise ValueError("Schur complement")
    for parity in (C, P):
        short = [x for _, x, _ in pairs(b, 10) if dot(x, parity) % 2 == 0]
        if any(x[-1] for x in short) or not spans(short + [unit[-1]]):
            raise ValueError("short vectors in W")
    return counts
