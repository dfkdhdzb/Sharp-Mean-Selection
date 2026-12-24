"""Shared interval operations for the frozen branch and anchor."""
from math import isqrt

if not __debug__:
    raise RuntimeError('Assertions required')


S = 1 << 48


class I:
    """Closed interval [a/S,b/S]. Scalar operands are ordinary integers."""
    __slots__ = 'a', 'b'

    def __init__(self, a, b):
        assert a <= b
        self.a, self.b = a, b

    def __repr__(self):
        return f'[{self.a/S:.9g},{self.b/S:.9g}]'

    def __add__(self, y):
        if type(y) is int:
            return I(self.a+y*S, self.b+y*S)
        return I(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __sub__(self, y):
        if type(y) is int:
            return I(self.a-y*S, self.b-y*S)
        return I(self.a-y.b, self.b-y.a)

    def __rsub__(self, y):
        return I(y*S-self.b, y*S-self.a)

    def __neg__(self):
        return I(-self.b, -self.a)

    def __mul__(self, y):
        if type(y) is int:
            return I(self.a*y, self.b*y) if y>=0 else I(self.b*y, self.a*y)
        p = self.a*y.a, self.a*y.b, self.b*y.a, self.b*y.b
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        assert y.a > 0
        return I(self.a*S//(y.a if self.a<0 else y.b),
                 -(-self.b*S//(y.b if self.b<0 else y.a)))

    def __rtruediv__(self, y):
        return I(y*S,y*S)/self

    def sqrt(self):
        assert self.a >= 0
        return I(isqrt(self.a*S), isqrt(self.b*S)+1)

    def intersect(self, y):
        a, b = max(self.a,y.a), min(self.b,y.b)
        return I(a,b) if a <= b else None

    def minimum(self, y):
        return I(min(self.a,y.a), min(self.b,y.b))

    def split(self):
        m = (self.a+self.b)//2
        assert self.a < m < self.b
        return I(self.a,m), I(m,self.b)


def first(z,v):
    """c at t_j(d), after rationalizing the square root."""
    s = z/(1-z)
    return (2*z-2+(-3+s+v*(2-3*s+2*v*s))/
            (1+((1+s*v)*(1-v)*(1-2*v)).sqrt()))/(1-z*v)
