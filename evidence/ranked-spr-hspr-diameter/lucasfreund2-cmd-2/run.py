"""Caterpillar ascent-score thresholds and one large HSPR witness.
See README for definitions, proof, and source credits.
"""

from array import array
import json
import random
import sys
from math import comb
from functools import lru_cache


def A(h, j):
    return sum(comb(h, i) for i in range(j + 1))


@lru_cache(None)
def D(h, j):
    # Separate optimization over forward and backward side branches.
    if not h:
        return 1, ()
    if j == 1:
        return 1 + h, ()
    a, sa = D(h - 1, j)
    b, sb = D(h - 1, j - 1)
    return max((a + A(h - 1, j - 1), sa), (b + A(h, j - 1), (h,) + sb))


def best(t):
    return max((D(m, t - m)[0], m, t - m, D(m, t - m)[1]) for m in range(1, t))


def trees(t):
    # Append detached subtrees first, then the spine and ordinary sides.
    n, m, w, steps = best(t)
    N = n - 1
    levels = [[] for _ in range(m + 1)]
    parent = []

    def vertex(h, p):
        i = len(parent)
        levels[h].append(i)
        parent.append(p)
        return i

    def normal(h, j, p):
        if not h or not j:
            return
        i = vertex(h, p)
        normal(h - 1, j - 1, i)
        normal(h - 1, j, i)
        return i

    roots = {}
    for i, h in enumerate(reversed(steps)):
        roots[h] = normal(h, w - len(steps) + i, -1)
    j = w
    p = -1
    for h in range(m, 0, -1):
        p = vertex(h, p)
        if h in roots:
            parent[roots[h]] = p
            j -= 1
        else:
            normal(h - 1, j - 1, p)
    assert len(parent) == N
    order = [k for level in reversed(levels) for k in reversed(level)]
    rank = [0] * N
    for r, i in enumerate(order):
        rank[i] = r
    P = list(range(-1, N - 1))
    Q = [rank[parent[i]] if parent[i] >= 0 else -1 for i in order]

    def slots(R):
        free = [2] * N
        for p in R[1:]:
            free[p] -= 1
        return [v for v in reversed(rank) for _ in range(free[v])]

    U, V = slots(P), slots(Q)
    d = w + 1 - len(steps)
    P.extend(U)
    Q.extend(V[d:] + V[:d])
    Z = [0] * (2 * N + 1)
    l = N
    k = 0
    for v in rank:
        while l >= 0 and U[l] == v:
            Z[l + N] = k
            k += 1
            l -= 1
        Z[v] = k
        k += 1
    return P, Q, Z


def route(p, q, z, seed=310):
    # Only the path itself will be trusted after a fresh replay.
    rng = random.Random(seed)
    N = len(p) // 2
    P = p[:]

    def kids(R):
        X = [[] for i in range(N)]
        for x in range(1, 2 * N + 1):
            X[R[x]].append(x)
        return X

    C = kids(P)
    T = kids(q)
    path = array("i")

    def act(v, x, y):
        h, k = P[v], P[y]
        C[h].remove(v)
        C[h].append(x)
        C[k].remove(y)
        C[k].append(v)
        C[v].remove(x)
        C[v].append(y)
        P[x], P[v], P[y] = h, k, v

    def allowed(v, x, y):
        h, k = P[v], P[y]
        return (z[x] < z[v]) + (z[v] < z[h]) - (z[x] < z[h]) == 1 and (z[y] < z[v]) + (
            z[v] < z[k]
        ) - (z[y] < z[k]) == 0

    # Near the top, explore alternative orders of the last child moves.
    def step(v):
        nonlocal calls
        calls += 1
        if calls > 2500:
            return False
        if not v:
            return True
        X = sorted(x for x in C[v] if q[x] != v)
        if not X:
            return step(v - 1)
        options = [(x, y) for x in X for y in T[v] if P[y] != v]
        rng.shuffle(options)
        for x, y in options:
            if not allowed(v, x, y):
                continue
            act(v, x, y)
            path.extend((v, x, y))
            if step(v):
                return True
            act(v, y, x)
            del path[-3:]
        return False

    cutoff = min(900, N - 1)
    base = None
    for trial in range(1000):
        calls = 0
        v = N - 1 if trial == 0 else cutoff
        while v > 450:
            if v == cutoff and base is None:
                base = len(path)
            X = sorted(x for x in C[v] if q[x] != v)
            if not X:
                v -= 1
                continue
            options = [(x, y) for x in X for y in T[v] if P[y] != v]
            rng.shuffle(options)
            for x, y in options:
                if allowed(v, x, y):
                    act(v, x, y)
                    path.extend((v, x, y))
                    break
            else:
                break
        if v <= 450 and step(v):
            assert P == q
            return path
        if base is None:
            return None
        while len(path) > base:
            vv, xx, yy = path[-3:]
            act(vv, yy, xx)
            del path[-3:]


def gain(h, j):
    return A(h - 1, j - 2) - comb(h - 1, j)


def capacity(t):
    m, w = t - 1, 1
    h = 1
    correction = 0
    while h + w + 1 <= t:
        w += 1
        m -= 1
        correction += gain(h, w)
        while h <= t and gain(h, w) > 0:
            h += 1
    return A(m, w) + correction


def check_tree(P, N):
    assert len(P) == 2 * N + 1 and P[0] == -1
    counts = bytearray(N)
    for i in range(1, len(P)):
        assert 0 <= P[i] < min(i, N)
        counts[P[i]] += 1
    assert min(counts) == max(counts) == 2


def replay(p, q, z, path, t):
    N = len(p) // 2
    assert len(z) == 2 * N + 1
    seen = bytearray(len(z))
    for k in z:
        assert 0 <= k < len(z) and not seen[k]
        seen[k] = 1
    check_tree(p, N)
    check_tree(q, N)
    assert all(p[i] == i - 1 for i in range(N))

    def score(a):
        return sum(z[i] < z[a[i]] for i in range(1, len(a)))

    a, b = score(p), score(q)
    assert len(path) == 3 * (a - b)
    assert a - b == 2 * N - t and a - b > 3 * (N - 1) // 2
    current = p[:]
    for i in range(0, len(path), 3):
        v, x, y = path[i : i + 3]
        assert 0 < v < N and v < x <= 2 * N and v < y <= 2 * N
        assert current[x] == v and 0 <= current[y] < v
        current[x], current[v], current[y] = current[v], current[y], v
    assert current == q
    print("leaves", N + 1, "scores", a, b, "moves", a - b)
    return a - b


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sys.setrecursionlimit(10000)
    for t in range(2, 65):
        assert capacity(t) == best(t)[0]
    t = 31
    p, q, z = trees(t)
    moves = route(p, q, z)
    assert moves is not None
    assert len(p) // 2 + 1 == capacity(t) == 1149228
    distance = replay(p, q, z, moves, t)
    if sys.argv[1:] == ["--witness"]:
        for name, data in [
            ("source", p),
            ("target", q),
            ("position", z),
            ("moves", moves),
        ]:
            for i in range(0, len(data), 30000):
                print(json.dumps([name, i, list(data[i : i + 30000])]))
    print(json.dumps({"interval": [str(distance), str(distance)]}))
