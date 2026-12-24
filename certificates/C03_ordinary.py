"""普通末支的连续多项式检验，使用 SymPy，保留断言。"""
if not __debug__:
    raise RuntimeError('Enable assertions')
from math import comb
from sympy import symbols, cancel, Poly, Rational as Q, fraction, ZZ
a, i, t = symbols('a i t')
p0 = Q(21, 25)
tau = Q(1, 1200)

def calc(harm, seg):
    """Return A, P, -(A*N+R*P) before mapping the box to the orthant."""
    k = i + 1
    d = a + k
    T = k * (d - 1) / a
    p, e = (p0, t * tau) if seg == 0 else (p0 + Q(3, 50) * t, tau)
    delta = 2 * (p - p0) * tau
    z = (T - 1) * p + e
    r = z + p
    u = k - r
    L = k * (a + 1) / d + delta - (k + e) * p
    C = L - p * u
    M = k * (1 - p) - L
    U = u - L
    P = (r - p) * (C - (1 - p) ** 2) - p * (u - (1 - p)) ** 2
    N = (d - 1) * (r * L - k * p * u) - k * (r - k * p)
    if harm:
        C1 = i * a / (d - 2)
        T1 = i * (d - 2) / a + i * (i * i - 1) / (3 * a * (a - 1))
    else:
        C1 = i * (a + 1) / (d - 1)
        T1 = i * (d - 2) / a
    A = 1 + C1 - z * z / T1 - L - p * u - p * p
    R = M - 2 * k + (2 * z * r - M) / T1
    if not harm:
        A += (z - p0 * T1) / (600 * T1)
        R += (U - r + M * a / (8 * p0 * i)) / (600 * T1)
    A, P, N, R = map(cancel, (A, P, N, R))
    return [A, P, cancel(-A * N - R * P)]

def convert(poly, low, high):
    """Substitute a=(36*i+1000*X)/(1+X), then transform i,t on closed intervals."""
    terms = {}
    ma = Poly(poly, a, i, t, domain=ZZ).degree(a)
    for (na, ni, nt), c in Poly(poly, a, i, t, domain=ZZ).terms():
        for u in range(na + 1):
            for r in range(ma - na + 1):
                key = (u + r, ni + na - u, nt)
                terms[key] = terms.get(key, 0) + int(c) * comb(na, u) * comb(ma - na, r) * 1000 ** u * 36 ** (na - u)
    ma, mi, mt = [max(x) for x in zip(*terms)]
    for idx, L, U, N in [(1, low, high, mi), (2, 0, 1, mt)]:
        tmp = {}
        for k, c in terms.items():
            j = k[idx]
            for w in range(N + 1):
                key = k[:idx] + (w,) + k[idx + 1:]
                mult = sum((comb(j, b) * L ** (j - b) * U ** b * comb(N - j, w - b) for b in range(max(0, w + j - N), min(w, j) + 1)))
                tmp[key] = tmp.get(key, 0) + mult * c
        terms = tmp
    assert len(terms) == (ma + 1) * (mi + 1) * (mt + 1)
    assert min(terms.values()) > 0
    return len(terms)

def certify(expr, low, high):
    num, den = fraction(cancel(expr))
    return sum((convert(f, low, high) for f in (num, den)))
if __name__ == '__main__':
    assert (Q(3, 50) - Q(1, 37) - tau / (5 * p0)) ** 2 > tau / p0
    assert Q(3, 50) - Q(1, 37) - tau / (5 * p0) > 0
    d = a + i + 1
    T, T1 = ((i + 1) * (d - 1) / a, i * (d - 2) / a)
    knot = (a * (a + 1) - (a + Q(1, 2)) * (i - Q(3, 2))) / ((d - 1) * (d - 2))
    print('PASS child knot', certify(knot - ((T - 1) * Q(9, 10) + tau + Q(3, 50)) / T1, 4, 27))
    for low, high in [(1, 3), (4, 27)]:
        for seg in (0, 1):
            A, P, G = calc(low == 1, seg)
            counts = [certify(x, low, high) for x in (A, P / t if seg == 0 else P, G)]
            print('PASS i', low, high, 'segment', seg, 'coefficient counts', counts)
