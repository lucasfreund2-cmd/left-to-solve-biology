from math import comb, gcd
from fractions import Fraction as F


def stable(q):
    # Strict Routh test. Each row is scaled by a positive constant.
    a, b = q[::2], q[1::2]
    b = b + [0] * (len(a) - len(b))
    for _ in range(len(q) - 1):
        if b[0] <= 0:
            return False
        a, b = b, [b[0] * x - a[0] * y for x, y in zip(a[1:], b[1:])] + [0]
        g = gcd(*b) or 1
        b = [v // g for v in b]
    return True


def candidates(n, t, max_a):
    # All monic trace-one factors, padded zeros allowed. See README.
    u, v = t.numerator, t.denominator

    def visit(c, q):
        k = len(c)
        if k > n:
            if stable(q):
                yield tuple(c)
            return
        base = sum(
            comb(n - i, k - i) * x * u**i * v ** (k - i) for i, x in enumerate(c)
        )
        if k == 2:
            high = base + max_a * u**2
        elif k == 3:
            high = q[1] * q[2] - 1
        else:
            h = k // 2
            m = (n - k) // 2
            high = (h - 1) * (m + 1) * q[-2] ** 2 // (h * (m + 2) * q[-4])
        for a in range((-base) // (u**k) + 1, (high - base) // (u**k) + 1):
            yield from visit(c + [a], q + [base + a * u**k])

    yield from visit([1, -1], [1, n * v - u])


def shifted(c, t):
    n = len(c) - 1
    u, v = t.numerator, t.denominator
    return [
        sum(comb(n - i, j - i) * c[i] * u**i * v ** (j - i) for i in range(j + 1))
        for j in range(n + 1)
    ]


def pvalue(c, x):
    y = 0
    for a in c:
        y = x * y + a
    return y


def mul(c, d):
    out = [0] * (len(c) + len(d) - 1)
    for i, x in enumerate(c):
        for j, y in enumerate(d):
            out[i + j] += x * y
    return out


def factors_and_bounds():
    # Coefficients here refer to -N.
    for n in (4, 5, 6):
        actual = [p for p in candidates(n, F(3), 4) if p[-1]]
        expected = [(1, -1, 4, -2, i) for i in (1, 2, 3)] if n == 4 else []
        assert actual == expected
    assert stable(shifted(P, F(3709600006105, 10**12)))
    assert not stable(shifted(P, F(3709600006106, 10**12)))
    assert list(candidates(4, F(91, 25), 5)) == [P]
    # Residual factors of N with trace s>0.
    for limit, cost in [(8, 7), (10, 9)]:
        for d in range(1, limit + 1):
            for s in range(1, limit - d + 1):
                u = min((s + F(5, 3)) ** 2 + F(5, 9), (d - F(1, 3)) * s + 2 * d)
                assert u < cost * s + 2
    assert all(pvalue([1, 1, 4, 2, c], 7) % 29 for c in range(1, 4))
    assert pvalue(P, -7) == 2955
    assert all(7 ** (n - 29) * 2955**7 % n for n in range(29, 35))

    # Order 33 or 34, d=8, cap six, t>=91/25.
    options = [p for p in candidates(4, F(91, 25), 8) if p[-1]]
    assert options == [P] + [(1, -1, 6, -3, c) for c in range(1, 7)] + [
        (1, -1, 8, -4, c) for c in range(1, 14)
    ]
    assert all(pvalue(p, -8) % 17 for p in options)
    quintics = [
        p for p in candidates(5, F(91, 25), 8) if p[-1] and pvalue(p, -8) % 17 == 0
    ]
    assert quintics == [(1, -1, 8, -5, 12, -2), (1, -1, 8, -5, 14, -3)]
    assert all(8 * p[-1] % 7 not in (1, 6) for p in quintics)
    assert [p for p in options if pvalue(p, -8) % 11 == 0] == [(1, -1, 8, -4, 7)]
    for c in (1, 7):
        a = [1, 1, 4, 2, 1] if c == 1 else [1, 1, 8, 4, 7]
        # Both reduce to X^4+X^3+1 mod 2.
        assert [x % 2 for x in a] == [1, 1, 0, 0, 1]
    cubic = [1, -1, -1, -3]
    assert all(pvalue(cubic, i) % 7 for i in range(7))
    assert all((u - v) % 7 == 0 for u, v in zip(mul([1, 2], cubic), [1, 1, 4, 2, 1]))


P = (1, -1, 4, -2, 1)
# Cyclic mask data from woud420-30, desk #3446. See README for the source.
TABLES = (
    ((50, 1, 1, 65), (86, 64, 0, 1), (122, 0, 0, 16), (16, 14, 0, 12)),
    (
        (0, 0, 3, 12, 112),
        (44, 18, 64, 1, 0),
        (34, 16, 4, 9, 64),
        (3, 80, 4, 8, 32),
        (0, 18, 5, 8, 96),
    ),
)


def missing(table):
    k = len(table)
    n = 7 * k + int(k == 4)
    N = [[0] * n for _ in range(n)]
    for i, row in enumerate(table):
        for a in range(7):
            for j, mask in enumerate(row):
                for h in range(7):
                    N[7 * i + a][7 * j + (a + h) % 7] = (mask >> h) & 1
            if k == 4:
                N[7 * i + a][-1] = int(i != 0)
                N[-1][7 * i + a] = int(i == 0)
    perm = [7 * (i // 7) + (i + 1) % 7 if i < 7 * k else i for i in range(n)]
    for i in range(n):
        assert sum(N[i]) == 7 and N[i][i] == 0
        if k == 5:
            assert sum(r[i] for r in N) == 7
        for j in range(n):
            assert N[i][j] == N[perm[i]][perm[j]]
    return N


def characteristic(A):
    # Faddeev-LeVerrier recurrence, with exact integer division.
    n = len(A)
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    coeff = [1]
    for k in range(1, n + 1):
        cols = list(zip(*B))
        B = [[sum(x * y for x, y in zip(r, c)) for c in cols] for r in A]
        a, rem = divmod(-sum(B[i][i] for i in range(n)), k)
        assert not rem
        coeff.append(a)
        for i in range(n):
            B[i][i] += a
    assert not any(map(any, B))
    return coeff


def verify(table):
    N = missing(table)
    n = len(N)
    base = [1, -7] + [0] * (n - 29)
    for _ in range(7):
        base = mul(base, [1, 1, 4, 2, 1])
    assert characteristic(N) == base
    for eps, delta in [(F(1, 4), F(1, 2)), (F(1, 4), F(27, 40))]:
        assert 0 < eps < delta / (1 + delta)
        den = max(eps.denominator, delta.denominator)
        J = [
            [-1 if i == j else -1 - delta if x else -1 + eps for j, x in enumerate(row)]
            for i, row in enumerate(N)
        ]
        # Solve on the uniform line and check the full system, theta=1.
        activity = -F(1, sum(J[0]))
        assert activity > 0
        assert all(sum(x * activity for x in row) == -1 for row in J)
        scaled = [[int(x * den) for x in row] for row in J]
        assert all(a == b * den for r, s in zip(scaled, J) for a, b in zip(r, s))
        poly = characteristic(scaled)
        assert stable(poly)
        print(n, eps, delta, activity)


if __name__ == "__main__":
    factors_and_bounds()
    for table in TABLES:
        verify(table)
    print('{"interval":["1","1"]}')
