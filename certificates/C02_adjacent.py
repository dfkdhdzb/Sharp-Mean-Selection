from collections import Counter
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


def last(z,v):
    """c at t_(j+1)(d)."""
    s = z/(1-z)
    return (2*z-(1+s*(1-v))/(1+((1-s*v)*(1-v)).sqrt()))/(1-z*v)


def verify(z, v, c, lowered, slope):
    l, n, m, e = 1-z, 1-z*v, 1-z-z*v, 1-2*z*v
    b = 2+c*v
    F, y = 1+l*b, 1-z*b
    p = l*y
    E = (1-v)*l*b*b
    K = 1+v
    B = -3*z/n+2*z*z*(1+n)/(n*n)+l*c-(1-z/n)*first(z/n,v)/n
    if lowered:
        q = p+z*v*B
    
        if 50*(K*z).b > 3*S and max(p.b,q.b)*25 > 21*S:
            return None
        # a = v / (m*z), h0^2=a/1440. a can be infinite on a boundary.
        assert F.a>0 and m.a>0 and (m*z).b>0
        a0=I(v.a*S//(m*z).b, v.a*S//(m*z).b)
        cap=(10*a0).a>(F*F).b
        zero=(128*v).b < (5*F*F*m*z).a
        h=I(0,0) if cap or zero else slope*F/I(120*S,120*S)
        if (n*F-2-z*(1-v)+n*p*h).b <= 0:
            return 'exchange'
        L=I(0,0) if cap or B.b<=0 or (F-v*B).a>0 and (128*v).b < (5*(F-v*B)*(F-v*B)*m*z).a else I(0,(F*B).b//60+1)
        w=I(0,0) if not cap else a0/I(10*S,10*S)
    else:
        q = p+z*v*B
        t=I(S,S)
        h0 = t/(1200*z)
        if (z*v*1001).a<=S and 50*(K*z).b>3*S and max(p.b,q.b)*25>21*S:
            return None
        H = 192*h0-F
        w = 2*h0*I(max(0,H.a),max(0,H.b)).minimum(72*h0)
        h = I(0,0)
        if H.b>=0 and (120*h0-F).a<=0:
            h = h0 if H.a>0 and (120*h0-F).b<0 else h0*slope
        if (n*F-2-z*(1-v)+n*p*h).b <= 0:
            return 'exchange'
        L = I(0,0)
        if (H+v*B).b>0 and (120*h0-F).a<0 and B.b>0:
            L = 2*h0*I(max(0,B.a),B.b)
            Hcap = (F-120*h0)/v
            L = L.minimum(2*h0*I(max(0,Hcap.a),max(0,Hcap.b)))
    U = v+n*b-v*h
    R = v+n*y+z*v*h
    M = 1+v*l*b+v*p*h
    T = (1-v)*b-v*F*h
    D = (1-2*z+z*z*v)*l*b*b+b-1+v*(l+z*b*(2*z-3))
    X = (D-v*F-(1-v)*z*y+h*(n*z*F*F-z*z*E
         +2*p*(n+(1-2*z+z*z*v)*b)-K+p*z*v*h))
    P = E+h*(z*E+2*p*(1-v)*b-p*v*h)
    Lx, Lp = p-z*R, R-v*p
    if (lowered and Lp.a<0) or (P+w*Lp).a <= 0:
        return None
    if (T-v*w).b <= 0:
        return 'moment'
    Z = F-p*z*(1-v)/(l*m)+h
    tilt = B*(B*e/m-2*Z)+L
    A = F*F-(1-v)*(1/n-l*y*y/m)+v*tilt
    Y = b*c+l/n+y*y*(2*z-1)/m-F-3*p*y-z*(F*F-l*b*b)+tilt+3*p*h
    if min(A.a,q.a) <= 0:
        return None
    # Y is evaluated at a lower bound on w and decreases with true w.
    def passes(Y):
        return (not lowered or (A*Lx+Y*Lp).b<=0) and (A*X+Y*P+w*(A*Lx+Y*Lp)).b < 0
    if passes(Y+2*B*R-z*w):
        return 'common'
    if (q*e-v*m).a <= 0:
        return None
    Y = Y+m/e*(2*K*Z-M+2*z*T)-2*z*B*U-z*w*(1-m*(1-2*v)/e)
    if passes(Y):
        return 'separate'
    if lowered and 50*z.b <= 3*n.a:
        gain = 3*m/(5*n*e)*(K-n*m*M/(16*e))
        if passes(Y-gain):
            return 'terminal'
    return None




def cover(lowered):
    counts=Counter()
    def visit(z,v,c,depth=0):
        if (z*(2+4*v)).a>S:
            return
        z=I(z.a,min(z.b,-(-S*S//(2*S+4*v.a))))
        if lowered:
            if (z*(1+1001*v)).a>S:
                return
            z=I(z.a,min(z.b,-(-S*S//(1001*v.a+S))))
            if z.a>0:
                v=I(v.a,min(v.b,-(-S*S//(1001*z.a))))
        else:
            if (z*(1+1000*v)).b<S:
                return
            z=I(max(z.a,S*S//(S+1000*v.b)),z.b)
        c=c.intersect(I(first(z,v).a,last(z,v).b))
        if c is None:
            return
        label=verify(z,v,c,lowered,I(0,S))
        if not label and depth>18 and all(
            verify(z,v,c,lowered,I(u*S//8,(u+1)*S//8)) for u in range(8)):
            label='split'
        if label:
            counts[label]+=1
            return
        if depth>60:
            raise ArithmeticError(z,v,c,counts)
        box=z,v,c
        wt=(60,30,1) if lowered else (18+S//(3*z.a),10+S//(3*v.a),1)
        idx=max(range(3),key=lambda i:(box[i].b-box[i].a)*wt[i])
        for u in box[idx].split():
            visit(*box[:idx],u,*box[idx+1:],depth+1)
    v=I(0 if lowered else S//1000,S//2)
    visit(I(0,S//2),v,I(-6*S,S))
    print('PASS', 'd-k>=1000' if lowered else 'd-k<=999',counts,flush=True)
if __name__=='__main__':
    cover(True)
    cover(False)
