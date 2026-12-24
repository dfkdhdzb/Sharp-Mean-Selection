"""第 4 章，两类尾段的闭区间证书。"""
from collections import Counter
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

S = 1 << 52


class I:
    """闭区间 [a/S,b/S]。普通整数参数按真值计算。"""
    __slots__ = "a", "b"

    def __init__(self, a, b):
        assert a <= b
        self.a, self.b = a, b

    def __repr__(self):
        return f"[{self.a}/{S},{self.b}/{S}]"

    def __add__(self, y):
        if type(y) is int:
            return I(self.a + y*S, self.b + y*S)
        return I(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __sub__(self, y):
        if type(y) is int:
            return I(self.a - y*S, self.b - y*S)
        return I(self.a - y.b, self.b - y.a)

    def __rsub__(self, y):
        return I(y*S - self.b, y*S - self.a)

    def __neg__(self):
        return I(-self.b, -self.a)

    def __mul__(self, y):
        if type(y) is int:
            if y < 0:
                return I(self.b*y, self.a*y)
            return I(self.a*y, self.b*y)
        corners = self.a*y.a, self.a*y.b, self.b*y.a, self.b*y.b
        return I(min(corners)//S, -(-max(corners)//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        assert y.a > 0
        return I(self.a*S//(y.a if self.a < 0 else y.b),
                 -(-self.b*S//(y.b if self.b < 0 else y.a)))

    def __rtruediv__(self, y):
        return I(y*S, y*S)/self

    def sqrt(self):
        assert self.a >= 0
        return I(isqrt(self.a*S), isqrt(self.b*S)+1)

    def intersect(self, y):
        a, b = max(self.a, y.a), min(self.b, y.b)
        return I(a, b) if a <= b else None

    def minimum(self, y):
        return I(min(self.a, y.a), min(self.b, y.b))

    def split(self):
        t = (self.a + self.b)//2
        assert self.a < t < self.b
        return I(self.a, t), I(t, self.b)


def first(z, v):
    """父支右端 t_j(d) 经过有理化的 c 值。"""
    s = z/(1-z)
    return (2*z-2+(-3+s+v*(2-3*s+2*v*s))/
            (1+((1+s*v)*(1-v)*(1-2*v)).sqrt()))/(1-z*v)


def last(z, v):
    """父支左端 t_{j+1}(d) 经过有理化的 c 值。"""
    s = z/(1-z)
    return (2*z-(1+s*(1-v))/(1+((1-s*v)*(1-v)).sqrt()))/(1-z*v)


def cap(z, l, n, c, child_c):
    """d(t_j(d-1)-p)，无需除以 z 或 v。"""
    return -3*z/n+2*z*z*(1+n)/(n*n)+l*c-(1-z/n)*child_c/n


def terms(z, v, l, n, m, c, w, B, h):
    """仅用四则的标量恒等式，供区间证书与独立代数展开共用。"""
    b = 2+c*v
    F, y = 1+l*b, 1-z*b
    p = l*y
    E = (1-v)*l*b*b
    R = 1+h*v-z*(v+n*b+v*w)
    Z = R-v*p
    D = (1-2*z+z*z*v)*l*b*b+b-1+v*(l+z*b*(2*z-3))
    T = B*(2*(w-F+p*z*(1-v)/(l*m))+B*(1-2*z*v)/m)
    A = F*F-(1-v)*(1/n-l*y*y/m)+v*(T+1)
    P = (h-z*w)*E-p*(2*(1-v)*b*w+v*w*w)
    X = (h*(D-h*v*F)-(1-v)*z*y+p*z*v*w*w
         +w*(1+h*v+z*(z*E-n*F*F)+2*p*((-1+2*z-v*z*z)*b-n)))
    Y = (b*c+l/n+y*y*(2*z-1)/m-h*F-3*p*(y+w)-z*(F*F-l*b*b)
         +T+2*B*R+1)
    M = -F+2*B*v
    H0 = A*X+Y*P
    H1 = A*(p-z*R)+Y*Z-z*P
    dH0 = A*(D-2*h*v*F+v*w)+M*P+Y*E
    dH1 = -A*z*v+M*Z+Y*v-z*E
    return P, A, M, H0, H1, dH0, dH1, E, R, Z, X, Y


def verify(box, mode):
    z, v, x, w = box
    # k >= j+2 且 k < floor(d/2) => 2j+6 <= d，即 z(2+6v) <= 1。
    if z.a*(2*S+6*v.a) > S*S:
        return "outside"
    l, n, m = 1-z, 1-z*v, 1-z-z*v
    if mode == "kink":
        c = last(z, v)
    else:
        c = x.intersect(I(first(z, v).a, last(z, v).b))
        if c is None:
            return "empty"
    if mode != "smooth":
        w = w.intersect(I(-S//4, ((1-v)/(l*m)).sqrt().b))
        if w is None:
            return "empty"
    F = 1+l*(2+c*v)
    if (n*F-2-v).b <= -S//8:
        return "exchange"
    B = (2-3*z).minimum(cap(z, l, n, c, first(z/n, v)))
    P, A, M, H0, H1, dH0, dH1, *_ = terms(z, v, l, n, m, c, w, B, 2)
    if min(P.a, A.a) > 0 and max(M.b, H0.b, H1.b, dH0.b, dH1.b) < 0:
        return "delete"
    return None


def run_one(mode):
    assert mode in ("smooth", "kink")
    counts = Counter()
    weights = (14, 9, 0, 2) if mode == "kink" else (15, 12, 1, 2)

    def visit(box, depth):
        label = verify(box, mode)
        if label:
            counts[label] += 1
            return
        assert depth < 60, (mode, box)
        axis = max(range(4), key=lambda i: (box[i].b-box[i].a)*weights[i])
        for half in box[axis].split():
            visit(box[:axis]+(half,)+box[axis+1:], depth+1)

    z = v = I(0, S//2)
    x = I(0, 0) if mode == "kink" else I(first(z, v).a, last(z, v).b)
    w = I(-S//4, 0 if mode == "smooth" else 2*S)
    visit((z, v, x, w), 0)
    print(mode, dict(sorted(counts.items())), "leaves", sum(counts.values()), flush=True)
    return counts


if __name__ == "__main__":
    run_one("smooth")
    run_one("kink")
