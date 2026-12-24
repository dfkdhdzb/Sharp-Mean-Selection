"""Exact interval certificate for k=j at a switch of the terminally lowered envelope.

No input files, external libraries or assumptions on floating point arithmetic.
"""
from math import isqrt
from time import perf_counter

SCALE = 1 << 60


class Box:
    """A closed interval with both endpoints measured in units of 2**-60."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        if isinstance(other, int):
            return Box(self.lo + other*SCALE, self.hi + other*SCALE)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            if other < 0:
                return Box(self.hi*other, self.lo*other)
            return Box(self.lo*other, self.hi*other)
        vals = (self.lo*other.lo, self.lo*other.hi,
                self.hi*other.lo, self.hi*other.hi)
        return Box(min(vals)//SCALE, -((-max(vals))//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            assert other > 0
            return Box(self.lo//other, -((-self.hi)//other))
        assert other.lo > 0
        return self * Box(SCALE**2//other.hi, -((-SCALE**2)//other.lo))

    def __rtruediv__(self, other):
        return Box(other*SCALE, other*SCALE) / self

    def sqrt(self):
        assert self.lo >= 0
        return Box(isqrt(self.lo*SCALE), isqrt(self.hi*SCALE)+1)

    def split(self):
        mid = (self.lo + self.hi)//2
        assert self.lo < mid < self.hi
        return Box(self.lo, mid), Box(mid, self.hi)


def verify(y, w, lowered):
    # t=1/(j-1), w=sqrt(1-2t), c=sqrt((1-t)/(1+yt)).
    t = (1-w*w)/2
    yt = y*t
    a = 1+y+yt
    b = 1+y
    e = 1+y*(1-t)
    s = 1+yt
    c = ((1-t)/s).sqrt()
    p = s*(1-y*c)/(a*b)
    g = (2+y+yt+s*c)/(a*b)
    v = (1-t+s*c)/b
    cap = s*(2*(1-y*c)+2*a*c/(1+w))/(a*b*e)
    if lowered:
        gap = (33-30*y)/20
        lift = 3*gap*(16-gap)/80-g*b*b*cap/60
        xmax = c+g/120
    else:
        gap = (11-12*y)/8
        lift = Box(0,0)
        xmax = c
    lam = cap-gap/b
    loss = (1-t)*(1/(a*b)-p*p/s)
    a0 = g*g-loss+t*lam*(e*lam-4*p)-lift*t/(b*b)
    a1 = -2*t*lam
    base = -2*(2*c*s*s+2*yt*yt+yt*y+5*yt+y*y+2*y+3)/(b*a*a)
    b0 = base+b*lam*(e*lam-4*p)-lift/b+2*lam*(1+t)*b*p
    b1 = 3*p-2*lam*e
    q0 = -p*y*(1+t)*(1+t)/a
    q1 = b*(1+p)*g-1-t
    p1 = y*v*v/a+2*p*v
    p2 = -p*t
    h0 = a0*q0
    h1 = a1*q0+a0*q1+p1*b0
    h2 = a1*q1+p1*b1+p2*b0
    h3 = p2*b1
    # h0 < 0 follows from a0>0 and q0<0 at y>0.
    x = xmax
    z1 = 3*h0+x*h1
    z2 = 3*h0+x*(2*h1+x*h2)
    z3 = h0+x*(h1+x*(h2+x*h3))
    if min(lam.lo, a0.lo, (a0+x*a1).lo, (p1+x*p2).lo,
           -z1.hi, -z2.hi, -z3.hi) <= 0:
        return False
    if not lowered:
        return True
    # Coefficient of the nonnegative parent correction.
    w0 = a*p*b0+p*b*a0
    w1 = yt*b0+a*p*b1+p*b*a1-y*p1
    w2 = yt*b1-y*p2
    return max(w0.hi, (2*w0+x*w1).hi, (w0+x*(w1+x*w2)).hi)<0


def run(lowered):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = perf_counter()
    if lowered:
        stack = [(Box(0, (SCALE+14)//15), Box(0,SCALE), 0)]
    else:
        stack = [(Box(SCALE//16, SCALE//2), Box(49*SCALE//50,SCALE), 0)]
    leaves = depth = 0
    while stack:
        y, w, level = stack.pop()
        if verify(y,w,lowered):
            leaves += 1
            depth = max(depth, level)
            continue
        assert level < 38, (y.lo, y.hi, w.lo, w.hi)
        if 4*(y.hi-y.lo) >= w.hi-w.lo:
            stack.extend((half,w,level+1) for half in y.split())
        else:
            stack.extend((y,half,level+1) for half in w.split())
    print("PASS k=j at switches (%s): %d boxes, depth %d, %.2fs" %
          ("lowered" if lowered else "plain",leaves,depth,perf_counter()-start))


if __name__ == "__main__":
    run(True)
    run(False)
