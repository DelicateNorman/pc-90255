"""Independent rational checks of determinant and Gaussian factors."""

from fractions import Fraction as Q
from itertools import combinations
from random import Random


def det(rows):
    a = [list(map(Q, row)) for row in rows]
    ans = Q(1)
    for i in range(len(a)):
        if not a[i][i]:
            j = next((j for j in range(i + 1, len(a)) if a[j][i]), None)
            if j is None:
                return Q(0)
            a[i], a[j] = a[j], a[i]
            ans = -ans
        x = a[i][i]
        ans *= x
        for j in range(i + 1, len(a)):
            if a[j][i]:
                y = a[j][i] / x
                for k in range(i, len(a)):
                    a[j][k] -= a[i][k] * y
    return ans


def trees(b, edges):
    t = 0
    for sub in combinations(edges, b - 1):
        reached = {0}
        for _ in range(b):
            for x, y in sub:
                if x in reached or y in reached:
                    reached.update([x, y])
        t += len(reached) == b
    return t


def check(d, b, edges):
    m = len(edges)
    q = d - 1
    arcs = [a for e in edges for a in (e, e[::-1])]
    # Lift eigenvalue zero to one by adding the constant projection.
    delta = det(
        [
            [
                int(i == j) - Q(int(y == u and i ^ 1 != j), q) + Q(1, 2 * m)
                for j, (u, _) in enumerate(arcs)
            ]
            for i, (_, y) in enumerate(arcs)
        ]
    )
    t = trees(b, edges)
    assert (
        delta
        == (1 - Q(1, q * q)) ** (m - b) * (1 - Q(1, q)) * Q(1, q) ** (b - 1) * b * t
    )
    # Independent slice covariance from all binary rows, not its closed form.
    words = list(combinations(range(d), d // 2))
    cov = [
        [
            Q(
                sum((2 * (i in w) - 1) * (2 * (j in w) - 1) for w in words),
                4 * len(words),
            )
            for j in range(q)
        ]
        for i in range(q)
    ]
    amp = Q(1, 2**q) / det(cov)
    gamma = 1 / (cov[0][0] - cov[0][1]) - 2
    const = amp**b * Q(1, 2**m) * gamma ** (-(m - b + 1)) / t
    assert const * delta == m
    eta = (Q(1, b) - Q(1, m)) / 2
    assert const**2 * delta**2 * eta == Q(d * (d - 2) * b, 8)
    return delta


rng = Random(248)
seen = set()
for d in (4, 6, 8):
    for b in range(1, 5):
        for _ in range(3):
            edges = [(i, (i + 1) % b) for i in range(b)]
            ports = list(range(b)) * (d - 2)
            rng.shuffle(ports)
            edges += list(zip(ports[::2], ports[1::2]))
            seen.add((d, b, check(d, b, edges)))
print(
    f"36 connected bases, {len(seen)} distinct degree/order/determinant triples; constants exact."
)
