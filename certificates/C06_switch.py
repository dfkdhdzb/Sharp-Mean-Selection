"""真交点末层的连续参数证书。仅需 Python 标准库。"""
from collections import Counter
from math import isqrt
from time import perf_counter

if not __debug__:
    raise RuntimeError("请启用断言")
S = 1 << 62


class I:
    """端点以 1/S 为单位的闭区间，int 作为原值输入。"""
    __slots__ = "l", "h"
    def __init__(self, l, h):
        assert l <= h
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        if type(other) is int:
            return I(self.l + S*other, self.h + S*other)
        return I(self.l + other.l, self.h + other.h)

    __radd__ = __add__

    def __sub__(self, other):
        if type(other) is int:
            return I(self.l - S*other, self.h - S*other)
        return I(self.l - other.h, self.h - other.l)

    def __rsub__(self, other):
        return I(other*S - self.h, other*S - self.l)

    def __mul__(self, other):
        if type(other) is int:
            if other < 0:
                return I(self.h*other, self.l*other)
            return I(self.l*other, self.h*other)
        a,b,c,d = self.l,self.h,other.l,other.h
        v = a*c,a*d,b*c,b*d
        return I(min(v)//S, -(-max(v)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int:
            assert other>0
            return I(self.l//other, -(-self.h//other))
        assert other.l>0
        return self * I(S*S//other.h, -(-S*S//other.l))

    def __rtruediv__(self, other):
        return I(other*S,other*S)/self

    def sqrt(self):
        assert self.l>=0
        return I(isqrt(self.l*S),isqrt(self.h*S)+1)

    def pos(self):
        return I(max(0,self.l),max(0,self.h))

    def cap(self, other):
        return I(min(self.l,other.l),min(self.h,other.h))

    def split(self):
        m = (self.l+self.h)//2
        assert self.l < m < self.h
        return I(self.l,m),I(m,self.h)


def rat(n,d):
    return I(n*S//d,-(-n*S//d))


lo,hi,top,tau = rat(21,25),rat(9,10),rat(1,10000),rat(1,1200)


def negative(coeffs, a, b):
    """上端点多项式在 [a/S,b/S] 上的 4 次 Bernstein 系数，精确整数。"""
    assert 0<=a<=b
    f,g,h,i,j = (k.h for k in coeffs)
    f,g,h,i = f*S**4,g*S**3,h*S**2,i*S
    d=b-a
    c0 = f+a*(g+a*(h+a*(i+a*j)))
    c1 = d*(g+a*(2*h+a*(3*i+4*a*j)))
    c2 = d*d*(h+a*(3*i+6*a*j))
    c3 = d**3*(i+4*a*j)
    c4 = d**4*j
    return bern(12*c0,12*c0+3*c1,12*c0+6*c1+2*c2,
                12*c0+9*c1+6*c2+3*c3,12*(c0+c1+c2+c3+c4),6)


def bern(a,b,c,d,e,depth):
    """次数 4 的中点细分。左右两段分别乘 16，避免除法。"""
    if max(a,b,c,d,e)<0:
        return True
    if depth==0 or max(a,e)>=0:
        return False
    m = a+4*b+6*c+4*d+e
    if m>=0:
        return False
    return (bern(16*a,8*(a+b),4*(a+2*b+c),2*(a+3*b+3*c+d),m,depth-1)
            and bern(m,2*(b+3*c+3*d+e),4*(c+2*d+e),8*(d+e),16*e,depth-1))


def check(y,t):
    """检验整块。失败返回 None，外层必须继续二分。"""
    yt = y*t
    w = (1-2*t).sqrt()
    b = 1+y
    a = b+yt
    e = 1+y*(1-t)
    m = 1+yt
    c = ((1-t)/m).sqrt()
    G = (2+y+yt+m*c)/(a*b)
    p = 1-y*G
    if p.l<=0 or ((1+t)*b*p-t).l<=0:
        return
    V = (1-t+m*c)/b
    cut = 2*m*c/(b*(1+w))
    L = (2*p+cut)/e
    cap = p+yt*L
    delta = ((p-lo).pos()/600).cap(top)
    shift = tau/y if p.h>=lo.l and p.l<=hi.h else I(0,0)
    mx = c+shift
    d0 = delta/(y*y)
    p1 = y*V*V/a+2*p*V
    p2 = -p*t
    if (p1+p2*mx).l<=0:
        return
    # P0..2 为 tP/y² 的幂系数，F0..2 为 t[N-(d-1)P]/y-tP/y² 的幂系数。
    P0 = a*p*d0
    P1 = p1+yt*d0
    P2 = p2
    F0 = -p*y*(1+t)*(1+t)/a-yt*p*d0
    F1 = p-t+(1+p)*t*p+y*V*(1+t)/a-yt*d0
    F2 = -p2
    ab2 = a*a*b*b
    t2 = t*t
    # A0..2 和 C0..2 先取截断为零、子修正等于父修正的部分。
    A0 = (5-t+4*c*m*m+y*(2+7*t-t2+y*(1+3*t2)))/ab2-4*t*p*p/e
    A1 = -4*t*p/e
    A2 = -t/e
    if (A0+mx*(A1+mx*A2)).l<=0:
        return
    C0 = -(1+t+y*(4*c*m*m+8+3*t+t2+y*(5+12*t+t2+y*(2+2*t+4*t2))))/ab2
    C0 += (4*yt*p*p-(1+t)*(1/a+p)/2)/e-(1-t/(2*e))*delta/y
    C1 = A1+p+t*((1+4*y)*p-y*G/2)/e
    C2 = A2-(b-2*yt)/e

    def mode(fine):
        # fine 用仿射界，另一种用常数界。A,B,C,D 分别为更新后的
        # A0,A1,C0,C1，二次项不变。截断放宽只改变两个常数项。
        if fine:
            den = 600*y*e
            A = A0+2*p*t/den
            B = A1+t/den
            C = C0+(2*p*t+(1-t)*b*p+(y*(1+t)/a-t*delta)/2)/den
            D = C1+(t+e+yt*p/2)/den
        else:
            extra = (L/(600*y)).cap((hi-p).pos()/(600*yt*y)).cap((cap-lo).pos()/(600*yt*y))
            A,B = A0+t*extra,A1
            C,D = C0+(b+t)*extra,C1

        def ok(A,C,lower,upper):
            h0 = A*F0+C*P0
            h1 = A*F1+B*F0+C*P1+D*P0
            h2 = A*F2+B*F1+A2*F0+C*P2+D*P1+C2*P0
            h3 = B*F2+A2*F1+D*P2+C2*P1
            h4 = A2*F2+C2*P2
            return negative((h0,h1,h2,h3,h4),lower,upper)
        if not ok(A,C,0,min(mx.h,cut.h)):
            return False
        if mx.h<=cut.l:
            return True
        # 对 X >= X_c，用 W=(X_m-X_c)_+ 并把 u 放宽至 u_j。
        W = (mx-cut).pos()
        return ok(A+t*W*W/e,C+((t+b)*W*W+W*(yt*G+y*V))/e,cut.l,mx.h)

    if mode(False):
        return "constant"
    if (p.l>=lo.h and p.h<=hi.l and 100*y.h<=7*S and (a*p-t/2-e*lo).l>=0 and mode(True)):
        return "affine"


def run():
    now=perf_counter()
    stack=[(I(S//500,S//2),I(S//500,S//2),0)]
    count=Counter()
    deepest=0
    while stack:
        y,t,level=stack.pop()
        # yt >= 1/1000。裁剪时下界取整向下，保留整个可行交集。
        if 1000*y.h*t.h < S*S:
            continue
        t=I(max(t.l,S*S//(1000*y.h)),t.h)
        y=I(max(y.l,S*S//(1000*t.h)),y.h)
        verdict=check(y,t)
        if verdict:
            count[verdict]+=1
            deepest=max(deepest,level)
            continue
        assert level<50, (y.l/S,y.h/S,t.l/S,t.h/S)
        if 5*(y.h-y.l)>=(t.h-t.l):
            stack.extend((part,t,level+1) for part in y.split())
        else:
            stack.extend((y,part,level+1) for part in t.split())
    print("PASS terminal switches",dict(count),"max depth",deepest,
          "seconds",round(perf_counter()-now,3),flush=True)


if __name__=="__main__":
    run()


