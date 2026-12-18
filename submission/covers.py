"""Small exact lift expectations by direct enumeration and by projection."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial, comb, prod


def orientations(n, edges, r):
    # coefficient of prod x_i^r in prod_edges(x_i+x_j)
    dp = {(0,) * n: 1}
    for e in edges:
        new = Counter()
        for v, c in dp.items():
            for i in e:
                if v[i] < r:
                    new[v[:i] + (v[i] + 1,) + v[i + 1 :]] += c
        dp = new
    return dp[(r,) * n]


def cycles(n, edges):
    # No common rooting convention with projected walks.
    adj = [[0] * n for _ in range(n)]
    counts = Counter()
    for i, j in edges:
        if i == j:
            counts[1] += 1
        else:
            counts[2] += adj[i][j]
            adj[i][j] += 1
            adj[j][i] += 1

    def extend(path, w):
        i = path[-1]
        if len(path) >= 3 and path[1] < i:
            counts[len(path)] += w * adj[path[0]][i]
        for j in range(path[0] + 1, n):
            if adj[i][j] and j not in path:
                extend(path + [j], w * adj[i][j])

    for i in range(n):
        extend([i], 1)
    return counts


def exact(d, b, base, N):
    total = 0
    hist = Counter()
    for ps in product(list(permutations(range(N))), repeat=len(base)):
        edges = [
            (x * N + i, y * N + p[i]) for (x, y), p in zip(base, ps) for i in range(N)
        ]
        total += orientations(b * N, edges, d // 2)
        hist.update(cycles(b * N, edges))
    scale = factorial(N) ** len(base)
    return Q(total, scale), [Q(hist[j], scale) for j in range(1, b * N + 1)]


def expected(d, b, base, N):
    # exact raw count corresponding to (4)
    ways = Counter({(0,) * d: 1})
    half = list(combinations(range(d), d // 2))
    for _ in range(N):
        acc = Counter()
        for u, c in ways.items():
            for w in half:
                acc[tuple(v + (i in w) for i, v in enumerate(u))] += c
        ways = acc
    ans = Q(0)
    for k in product(range(N + 1), repeat=len(base)):
        a = [[] for _ in range(b)]
        for (x, y), h in zip(base, k):
            a[x].append(h)
            a[y].append(N - h)
        ans += Q(prod(ways[tuple(row)] for row in a), prod(comb(N, h) for h in k))
    return ans


def project(b, base, N):
    arcs = [edge for x, y in base for edge in [(x, y), (y, x)]]
    hist = [Q(0)] * (b * N)
    bad = hist.copy()
    falling = [prod(range(N - j + 1, N + 1)) for j in range(N + 1)]

    def extend(path, r, s):
        a = path[-1]
        v = arcs[a][1]
        if v == arcs[path[0]][0] and (a ^ 1) != path[0]:
            j = len(path)
            assert max(s) <= N and sum(x * x for x in r) >= sum(x * x for x in s)
            num = prod(falling[x] for x in r)
            den = prod(falling[x] for x in s)
            assert num <= den
            hist[j - 1] += Q(num, 2 * j * den)
            bad[j - 1] += Q(num, 2 * j * N**j)
        if r[v] == N:
            return
        r[v] += 1
        for i, (x, _) in enumerate(arcs):
            if x == v and i != (a ^ 1):
                s[i // 2] += 1
                extend(path + [i], r, s)
                s[i // 2] -= 1
        r[v] -= 1

    for a, (v, _) in enumerate(arcs):
        r = [0] * b
        s = [0] * len(base)
        r[v] = s[a // 2] = 1
        extend([a], r, s)
    return hist, bad


runs = wrong = 0
for d, b, base, sizes in [
    (4, 1, [(0, 0)] * 2, [1, 2, 3, 4]),
    (4, 2, [(0, 1)] * 4, [1, 2, 3]),
    (4, 2, [(0, 1), (1, 0), (1, 1), (0, 0)], [2, 3]),
    (4, 3, [(0, 1), (1, 2), (2, 0)] * 2, [2]),
    (6, 1, [(0, 0)] * 3, [2, 3]),
]:
    for N in sizes:
        assert all(sum(edge.count(v) for edge in base) == d for v in range(b))
        num, count = exact(d, b, base, N)
        pred, bad = project(b, base, N)
        assert num == expected(d, b, base, N) and pred == count
        wrong += int(bad != count)
        runs += factorial(N) ** len(base)
        print(d, b, N, num, sum(t * Q(1, d - 1) ** j for j, t in enumerate(count, 1)))
assert wrong >= 6
print(f"{runs} labeled covers; raw orientation means and every cycle length match.")
print(f"Replacing injections by independent target choices fails in {wrong} families.")
