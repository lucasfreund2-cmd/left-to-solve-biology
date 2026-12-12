"""Uniform adjacent NK, K=1. All proof steps use integers or fractions."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial, lcm
import json


def require(ok):
    if not ok:
        raise ArithmeticError("failed certificate")


def moment(i, k):
    """Derivative i of T[u^k] at the midpoint u=0, u in [-1,1]."""
    if i == 0:
        if k % 2:
            return F(1, 2*(k+2)) - F(1, 8*(k+3))
        return F(1, 2*(k+1))
    if i == 1:
        return F(0) if k % 2 else F(1, 2*(k+1)) - F(1, 4*(k+2))
    return F(-1, 4*(k+1)) if k % 2 else F(0)


def positive(p):
    # Sufficient on [-1,1], with no grid or evaluation error.
    return p[0] > sum(map(abs, p[1:]))


def inner(a, b):
    # Average product on [-1,1]. Even monomials integrate to 1/(k+1).
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j in range(i % 2, len(b), 2):
            c[i+j] += x*b[j]
    return sum(F(c[k], k+1) for k in range(0, len(c), 2))


def leading():
    d, scale, unit = 144, 10**225, 10**200
    cols = []
    for k in range(d+1):
        col = [moment(i, k)/factorial(i) for i in range(3)]
        col.append(F(-(-1)**k, 4*(k+1)*(k+2)*(k+3)))
        cols.append(col)
    den = lcm(*(x.denominator for col in cols for x in col))
    weights = [[int(den*x) for x in col] for col in cols]

    def image(a):
        """Return den*T(a), exactly, including all three highest terms."""
        b = [0]*(d+4)
        for k, x in enumerate(a):
            p, q, r, s = weights[k]
            b[0] += x*p
            b[1] += x*q
            b[2] += x*r
            b[k+3] = x*s
        return b

    # Discovery only. No convergence or accumulated-roundoff assumption.
    a = [scale] + [0]*d
    for _ in range(285):
        b = image(a)
        a = [scale*x//b[0] for x in b[:d+1]]

    b = image(a)
    q = (unit*b[0])//(den*a[0])
    h = a + [0]*3
    require(positive(h))
    require(positive([unit*y-q*den*x for x, y in zip(h, b)]))
    require(positive([(q+1)*den*x-unit*y for x, y in zip(h, b)]))
    rayleigh = inner(a, b)/(den*inner(a, a))
    require(F(q, unit) < rayleigh < F(q+1, unit))
    require(0 < q < q+1 < unit)
    return ["0."+str(x).zfill(200) for x in (q, q+1)]


def entries(m):
    """Taylor coefficients of I - z L (I - z V)^(-1) P through z^m."""
    a = [[[F(i == j)] for j in range(3)] for i in range(3)]
    for j in range(3):
        factor = 1
        for n in range(m):
            k = j+3*n
            for i in range(3):
                a[i][j].append(-factor*moment(i, k)/factorial(k))
            factor *= F(-(-1)**k, 4)
    return a


def signed_perms():
    for p in permutations(range(3)):
        inv = sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))
        yield p, (-1)**inv


def determinant_sign(z, a):
    """Enclose the analytic determinant at an exact rational z."""
    m = len(a[0][0])-1
    r = abs(z)
    require(r/(4*(3*m+1)*(3*m+2)*(3*m+3)) < F(1, 2))
    tail = 2*r**(m+1)/(4**m*factorial(3*m))
    def horner(c):
        y = F(0)
        for x in reversed(c):
            y = y*z+x
        return y
    b = [[horner(c) for c in row] for row in a]
    bound = max(abs(x) for row in b for x in row) + tail
    error = 18*tail*bound**2
    det = sum(s*b[0][p[0]]*b[1][p[1]]*b[2][p[2]] for p, s in signed_perms())
    require(abs(det) > error)
    return 1 if det > 0 else -1


def traces(a):
    """Coefficients of -z D'/D, exact at every computed order."""
    m = len(a[0][0])-1
    d = [F(0)]*(m+1)
    for p, s in signed_perms():
        v = [F(s)]
        for i, j in enumerate(p):
            w = [F(0)]*(m+1)
            for k, x in enumerate(v):
                for h, y in enumerate(a[i][j][:m+1-k]):
                    w[k+h] += x*y
            v = w
        d = [x+y for x, y in zip(d, v)]
    require(d[0] == 1)
    t = [F(0)]
    for n in range(1, m+1):
        t.append(-n*d[n]-sum(d[k]*t[n-k] for k in range(1, n)))
    return t


def main():
    endpoints = leading()
    a = entries(26)
    lo_b, hi_b = F('0.08014346640499975'), F('0.08014346640499976')
    lo_c, hi_c = F('0.00992059546529230'), F('0.00992059546529231')
    for x, y in [(-hi_b, -lo_b), (lo_c, hi_c)]:
        require(determinant_sign(1/x, a)*determinant_sign(1/y, a) == -1)
    t = traces(a)
    require(t[1:3] == [F(1, 2), F(1, 3)])
    require(0 < t[2]-F(endpoints[0])**2-lo_b**2-lo_c**2 < F('0.00282')**2)
    for n in (2, 3, 4, 5, 6, 8):
        print("N =", n, "expected peaks =", 2**n*t[n])
    print(json.dumps({"interval": endpoints}))


if __name__ == "__main__":
    main()
