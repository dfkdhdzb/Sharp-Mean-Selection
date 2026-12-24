"""Independent d >= 25000 scalar certificate, from K=1 to fixed-layer separation.

Python 3.9+, standard library only. All inequalities use rational arithmetic.
No imports from the original manuscript code. Only displayed results are rounded.
"""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O or -OO")


def f(x):
    assert isinstance(x, (int, str, Q))
    return Q(x)


def edge(x, degree=2):
    x = f(x)
    assert x >= 0
    base = 10**12
    n = x.numerator * base**degree // x.denominator
    if degree == 2:
        k = isqrt(n)
    else:
        k, high = 0, 1 << ((n.bit_length() + degree - 1) // degree)
        while k + 1 < high:
            mid = (k + high) // 2
            if mid**degree <= n:
                k = mid
            else:
                high = mid
    left, right = Q(k, base), Q(k + 1, base)
    assert left**degree <= x < right**degree
    return left, right


def lo(x, degree=2):
    return edge(x, degree)[0]


def hi(x, degree=2):
    return edge(x, degree)[1]


def outward(x, sign):
    return sign * Q((sign*x.numerator*10**12)//x.denominator, 10**12)


E, X, A = map(f, (".0342", ".935", ".9986"))
S, T = f(".0305"), f(498)
VEC, COUNT = f("2.80"), f("3.50")
assert 25000*E**3 > 1
assert 1 - f("1.89")*E > X and 1 - E**2/f(".84") > A


def exp_top(x):
    """Sum through j=50, bound the rest by geometric comparison."""
    assert 0 <= x < 51
    term = total = f(1)
    for j in range(1,51):
        term *= x/j
        total += term
    return total + term*x/(51-x)


def exp_neg_top(x):
    assert x >= 0
    term = total = f(1)
    for j in range(1,81):
        term *= x/j
        total += term
    return 1/total


def tail(a, b, var, t):
    # Fix the dimensionless parameter a. Positive series in r=b/sqrt(var)
    # for B, (B-1)/r and (B-1-ar)/r² allow the same upper r throughout.
    r = outward(b/lo(var), -1)
    assert 0 < r <= 1
    B = outward(exp_top(a*r), -1)
    U = (B-1)/r
    neg = a*t/hi(var) - (B-1-a*r)/r**2
    return (8*B*B + 6*U*U + 27*B*U)*exp_neg_top(outward(neg,1))


def external():
    assert (8*exp_top(Q(1,4))+exp_top(f(1)))/3 < 5
    assert 2*exp_top(f(1)) < 6 and 8*exp_top(f(1)) < 22
    assert f(".071")**2/X**2 < f(".0058")
    assert 2*f(".17")/X < f(".364") and f("1.065")*f(".17") < f(".182")
    assert Q(22,7)/(2*f(".92")) < f("1.709")
    assert f("1.709")**3*f(".0058")*f(".55")/6 < f(".003")
    assert f("1.712")*f(".55") < f(".942") and f(".058")*f("4.16")**2 > 1
    assert f(".923")**2 < (2+lo(2))/4
    eps = tail(f("2.8"), f(".0058"), f(".0058")*f(".364"), f(".186"))
    vec = tail(f("3.9"), f(".071"), f(".182"), f(".923")*VEC)
    count = tail(f("4.5"), f(1), f(".32")*440, COUNT*lo(440))
    assert vec < f(".000384") and count < f(".000035")
    assert eps < f(".213") < f(".22") and 8*vec + count < f(".0032")
    assert f(".08")*(1-2*f(".22"))*(1-f(".22")) > f("4.24")*f(".0032")
    # Rank-two sign bound.
    prob = Q(2,9)*exp_neg_top((f("3.25")**2-6)/2)
    assert prob < f(".02271") and 16*(15*f(".02271"))**3 < 1
    print("new tails: eps %.10f, total %.10f" % (float(eps), float(8*vec + count)))


def curvature():
    b, h, z = f("1.19"), f(".544"), f("1.11")
    assert h*f(".0085")/(f(".42")*f(".824")) < f(".014")
    assert h/f(".42") < 2 and 1 - 2*S*f("1.003") > 0
    assert 1 + z/T < f("1.003") and f(".58")*(1+z/T) < 1
    assert 1 / (1-2*S*f("1.003"))**2 < b
    assert b*z*E**2 < f(".003")*f(".665")
    assert f(".665") - b*z*E**2 > f(".66")
    assert (f(".583")/E-z*E)*f(".66") > 1
    assert ((1-2*S)/(1-2*S*f("1.003")))**2 < f("1.001")
    assert 1/X < f("1.07") < z
    assert 2*b/(1-2*S*f("1.003")) < f("2.54")
    assert 4*f("1.335")*f("2.54")*z*f(".89")*E < f(".47")
    upper = 4*h*f("1.003")**2*f("1.001")/(1-2*S*f("1.003")) - 2*(1-h)**2
    assert upper + f(".47")*E < 2 and 2*f("1.07")**2/8 < f(".287")
    print("T V0'' upper %.10f" % float(upper + f(".47")*E))


def support():
    assert E * hi(f(".68")+f("1.89")**2) < f(".071")
    assert f(".088") * f("1.065") < Q(1,2) and f(".20")*f("1.065") < f(".32")
    assert f(".16") + f(".005") < f(".17") and X - f(".17") == f(".765")
    assert f(".80")*T > 398 and f(".42")/f(".088") > 4
    assert f("1.19")*f(".33")*f(".89") < f(".665")
    assert f("1.335")*E + f("1.19")*f(".33")*S < f(".059")
    assert f("1.19")*f("1.33")*S < f(".059")
    assert f(".67")*f(".947") > f(".630")
    assert A-2*f(".059")-f(".065")/f("6.70") > f(".86")
    assert 1-Q(22,148) > f(".84")
    assert 1/(4*(X-Q(1,2)/f("6.70"))) < f(".30")
    assert f(".065") / lo(A) < f(".066")
    assert 32/(1-Q(32,150)) < 41
    assert (1/f(".80")+1/f(".42"))/(4*X*T) < f(".002")
    rad = 1 + f(".17")/f(".765")
    move = (f(".053")*(1+VEC/f(".765"))
            + f("3.25")*hi(f(".053")**2*rad + Q(1,4*398**2))
            + (2-lo(1-Q(1,2)/(X*f("6.70"))))/lo(f("6.70")) + Q(1,398))
    assert move < f(".843") < f(".85")
    assert f("6.70")*f(".15") > 1 and f("6.76")*f("1.85") < 13
    total = 1+f(".065")+f(".053")*VEC/f(".765")+(COUNT+f("3.25"))/lo(T)+1/T
    assert total < f("1.564") < 1/f(".58")
    print("central displacement %.10f, total/T %.10f" % (float(move), float(total)))


def groups_and_density():
    assert f(".075")*f(".67")*(f(".30")*f(".947"))**2/2 > f(".00191")
    assert f(".75")-f(".30")*f(".947")/4 > f(".67")
    assert f(".30")**2/2 < f(".33")**2
    assert Q(12,25000)/f(".080") < f(".08")**2 and Q(6,25000) < f(".0155")**2
    for small in [True, False]:
        row = (".080", ".08", ".91", ".14", ".84", "8.2", ".0155", 190,
               "1.042", ".883", ".108") if small else (
               ".075", ".30", ".67", ".16", ".80", 14, ".093", 150,
               "1.276", ".705", ".344")
        F,W,v,p,tc,tau,sigma,m,zcap,acap,costcap = map(f, row)
        assert W + sigma*hi(F/(1-F)) < 1-v
        assert (1-F)*T*v > 4*f("6.76")
        assert f("6.70") + (2-v)*S < f("6.76")
        assert F + 4*f("6.76")/(v*T) < p and p + hi(p)*sigma < 1-tc
        assert f("6.70") / ((2-v)*S) > m
        db = 1/(1-2*(2-v)*S)**2
        assert db < f("1.19")
        cost = f(".000552")*db**2*2/F*(tau**2/12+f(".30"))
        assert cost < costcap
        R = W/(4*v)
        omega = db*W*S/4
        Z = 1 + (VEC/f(".765")+f("3.25")*hi(1+f(".17")/f(".765")))*tau*omega
        a = f("6.76")*(1+R)*(omega + Z/tau)
        assert Z < zcap and a < acap
        # Pairing bound (34); the remaining range follows by convexity in sqrt(y).
        assert R <= (f('.022') if small else f('.112'))
        R0 = f(".022") if small else f(".112")
        assert 2*R0+acap<=f(".929")
        assert all(hi(2*k)*(R0+acap/k)<f(".851") for k in (3,13))
        c = (2*f("1.066")**2+41*f(".066")**2)*R0**2/(2*f(".86")*f(".84"))
        assert c*((1+hi(3))/2)**2 < f(".041") and c*((1+hi(14))/2)**2 < f(".120")
        assert f(".929")+f(".041")<1 and f(".851")+f(".120")<1
        print("m >=  %d: Z %.9f, A %.9f, cost %.9f" % (m,float(Z),float(a),float(cost)))


def last_layer():
    assert f(".665")*f(".583")/E > 2 and f(".25")-f(".287")/T > f(".2494")
    assert A-2*f(".065") > f(".86")
    # b'=(a-2 delta)/(1-2t)^2 <= (1-2s)/(1-2t)^2 because b(s)<0.
    assert (1-2*S)/(1-2*f("1.40")*S)**2 < f("1.19")
    assert f("1.19")*f(".4")*f(".89") < f(".665")
    assert f("1.19")*f("1.4")*S < f(".065")
    assert f("1.19")*f(".16")/(1-2*f("1.4")*S) < f(".21")
    assert (f(".60") + f(".544")/f(".86")*f(".21")*S)/T < f(".0013")
    assert f(".544")*(1-2*S)/(1-2*f("1.40")*S) < f(".559")
    assert f(".0013")+f(".544")*f("1.079")*(1-2*S)/(1-2*f("1.079")*S) < f(".593")
    assert 27*f(".079")**2 > f(".16") and (26+hi(26*f(".16")))*S < f(".856") < X
    assert E**2/f(".84") + f(".065")**2 < f(".0057")
    assert X - f(".856")*f(".0057") > f(".930")
    assert f("2.856")*(1+f(".856")*f(".0057")/f(".930"))/X < f("3.08")
    shift = f(".0013")*f("3.08")+f(".559")/X*(
        hi(f(".32"))+(1+f(".0057")*f("2.856")/f(".930"))*(hi(26*f(".16"))+f(".16"))*S)
    var = f("1.40")*S/f(".930")*(f(".0013")*hi(26)+f(".559")*f(".40"))**2
    assert shift < f(".38302") < f(".387") and var < f(".002434") < f(".0025")
    assert hi(f(".387")**2+f(".0025"))-f(".387")**2 < f(".2494")
    assert 1/(f(".2494")-f(".0025")) < f("4.06")
    assert f(".387")+f("1.5") < 2
    assert 1-f("1.335")*E-4/T > f(".946") and f(".946")*T > 470
    assert (1+2/T)*Q(25000,24974) < f("1.011") and (1+2/T)*f(".58") < 1
    assert f(".079")+hi(Q(16,100*24974)) < f(".082")
    assert f(".0057")*f("3.08") < f(".018")
    assert f("1.065")+f(".018")+f("4.06")*(f(".593")+f(".387")*f(".018")) < f("3.52")
    assert f(".041")+hi(f(".041")**2+f("1.011")*S*f(".16")) < f(".123")
    assert (1-Q(1,470))*(1-2*f("1.011")*S) > f(".93")
    assert 32/(1-Q(32,24974)) < 33 and 4/(1-Q(32,24974)) < f("2.01")**2
    margin = (1 - f("2.01")*f("3.52")*f(".123")/f(".946")
              - (2*f("1.066")**2+33*f(".066")**2)*f(".123")**2
              / (2*f(".93")*f(".946")**2))
    assert margin > f(".05811126") > f(".058")
    print("regression shift %.10f, variance %.10f" % (float(shift), float(var)))
    print("local separation margin %.12f" % float(margin))


def comparison():
    """Variance comparison in (36)-(37). Two intervals, one concavity test."""
    lam, den, h = f(".544"), f(".824"), f(".383")
    assert 1-2*f(".088") == den
    assert lam*f(".0085")/(f(".42")*den) < f(".014")
    assert f("1.986") == 2 - f(".014")
    assert 6 < 25000 * f(".016")**2
    for first in (True, False):
        p, c, sig, bcap, slope = map(f, (
            (".14", ".84", ".016", ".16", ".051") if first else
            (".16", ".80", ".093", ".22", ".070")))
        r = lam*(hi(p)+(2-c)*sig)/(f(".986")*c*den)
        a = ((1/c-1)/4+f(".287")/(T*f(".42")))/(4*X*f(".998"))
        b = (2*r+r*r*sig)/(4*f(".998"))
        assert a < f(".018") and b < bcap
        assert (f(".287")+f(".018"))*E/f(".583")**2 < f(".032")
        assert bcap*hi(E)/f(".583") < slope
        left = f(".4") if first else f(".33")
        for u in (left, den/lam):
            gain = h*(f("1.986")-lam*(1+u/den))
            if first:
                assert gain > f(".108")+f(".032")/u**2+slope/u
            else:
                assert gain > f(".12")+f(".344")*(left/u)**2
    assert f(".032")/6+f(".070")/lo(6) < f(".12")
    assert Q(1,4)+f(".018")/T+f(".16")*hi(f(".16")/25000)+(
        f(".108")+f("1.544")*lam/den)*S*f(".16") < f(".60")


if __name__ == "__main__":
    external()
    curvature()
    support()
    groups_and_density()
    comparison()
    last_layer()
    print("Post-K=1 scalar inequalities passed.")
