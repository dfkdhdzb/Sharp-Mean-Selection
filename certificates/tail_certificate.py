"""Exact upper bounds for the repaired weighted tail inequality (A).

Only the Python standard library is needed. All proof checks use rational
arithmetic. The printed decimals are for inspection only.
"""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O")


def f(s):
    return Q(str(s))


_GRID = 10**12


def grid_floor(x):
    return Q((x * _GRID) // 1, _GRID)


def grid_ceil(x):
    return -grid_floor(-x)


def sqrt_lo(x):
    assert x >= 0
    return Q(isqrt((x * _GRID**2) // 1), _GRID)


def sqrt_hi(x):
    return sqrt_lo(x) + Q(1, _GRID)


def exp_hi(x):
    """Upper bound exp(x) by a power series with a geometric majorant."""
    assert 0 <= x <= 3
    term = total = Q(1)
    for k in range(1, 32):
        term *= x / k
        total += term
    return grid_ceil(total + (term * x / 32) / (1 - x / 33))


def exp_neg_hi(x):
    """The reciprocal of a Taylor lower bound for exp(x)."""
    assert x >= 0
    term = total = Q(1)
    for k in range(1, 80):
        term *= x / k
        total += term
    return grid_ceil(1 / total)


def tail(b, A, t, a):
    """Bound (A') for the four arguments in that order, using fractions."""
    b, A, t, a = map(f, (b, A, t, a))
    assert 0 < b*b <= A and t > 0 and a > 0
    r = grid_ceil(b / sqrt_lo(A))
    h = grid_floor(t / sqrt_hi(A))
    # At fixed a, each of B,U,Psi is increasing in r (positive series).
    # First substitute r_hi everywhere, including the denominators.
    B = exp_hi(a * r)
    U = (B - 1) / r
    psi = (B - 1 - a*r) / r**2
    loss = grid_floor(a*h - psi)
    if loss <= 0:
        return Q(1)
    return min(Q(1), grid_ceil((8*B**2 + 6*U**2 + 27*B*U) * exp_neg_hi(loss)))


def shortage_tails():
    # n>389. With m0 increasing, b/sqrt(A) decreases and t/sqrt(A) is fixed.
    m0 = 2 * Q(389) / f('.69')
    sq = tail('.006', f('.006')*f('.35'), '.20', 3)
    size = tail(1, m0, f('3.9') * sqrt_lo(m0), '3.5')
    assert sq < f('.088') and size < f('.136')
    assert sq + size < f('.23') < Q(1, 2)
    return sq + size
