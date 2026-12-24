"""Independent exact front certificate through K=1 for d>=25000.

Run python -B -X utf8 front_certificate.py next to tail_certificate.py.
No files or data are read from the original verification scripts. The loop
uses 420 subdivisions per unit, three passes, and integer-only cube roots.
"""
from fractions import Fraction as Q
from math import isqrt
from tail_certificate import shortage_tails, exp_neg_hi

if not __debug__:
    raise RuntimeError("Enable assertions")


def f(v):
    return Q(str(v))


def cbrt_floor(n):
    assert n >= 0
    a, b = 0, 1 << ((n.bit_length() + 2)//3)
    while b-a > 1:
        c = (a+b)//2
        if c**3 <= n:
            a = c
        else:
            b = c
    assert a**3 <= n < b**3
    return a


def root(x, power=2, ceil=False):
    assert x >= 0 and power in (2, 3)
    size = 10**10
    target = Q(x) * size**power
    y = target.numerator//target.denominator
    i = (isqrt if power == 2 else cbrt_floor)(y)
    v = Q(i, size)
    assert v**power <= x < (v + Q(1, size))**power
    return v + (Q(1, size) if ceil else 0)


def up(x, power=2):
    return root(x, power, ceil=True)


def radius(t, x):
    rho = 1/(2*x*t)
    assert 0 < rho < 1
    return (2 - rho/2 - root(1-rho))/root(t)


def projection_and_signs():
    alpha = f('6.1')**2/2
    assert (f('4.08')*9)**2 * alpha*exp_neg_hi(alpha-1) < f('.06')**2
    # The 0.06 mixture in section 12.7; the 0.08 mixture is checked in audit_post25.
    assert Q(22,7)/(2*f('.94')) < f('1.672')
    assert f('1.672')**3*f('.006')*f('.55')/6 < f('.003')
    assert f('1.675')*f('.55') < f('.938') and f('.062')*f('4.08')**2>1


def first_steps():
    dim, e0, x, a, n0, step, maxsize, ell, lo, hi, bins, next_k = (
        25000,'.0342','.935','.9986',718,'2.33','.265','.133','2.05','2.60',55,'7.1')
    e0, x, a, step, maxsize, ell, lo, hi, next_k = map(
        f,(e0, x, a, step, maxsize, ell, lo, hi, next_k))
    n = f('.84')/e0**2
    assert dim*e0**3>1 and n>n0 and 1-1/n>a
    assert f('.84')*up(f('.84'))+f('4.5')*e0<1 and 12*f('.84')*e0<1
    assert f('.63')*f('1.26')**2 > 1
    assert 1-f('1.89')*e0>x and 2*f('1.89')*e0<a
    assert f('1.89')-2*e0>f('1.78')
    assert f('1.26')*(f('1.26')+f('.89')-f('1.26')*f('.89')*e0)>2
    assert f('1.89')/(1-2*f('1.89')*e0/a)<f('2.30')
    # ((4.57-2e)e)/(a+5.36e) is increasing for fixed lower bound a.
    assert (f('4.57')-4*e0)*a-2*f('5.36')*e0**2>0
    assert 2*(f('4.57')-2*e0)*e0/(a+f('5.36')*e0)<maxsize<=2*ell
    assert step/(1+step/n)-maxsize > lo and step+maxsize<hi
    rad = radius(lo, x)
    # u<=0, and both endpoints of the positive u interval.
    assert rad+f('3.25')*f('1.89')*e0<x
    for slope in [Q(0), f('2.68')]:
        t = f('3.25')*up(1/f('.84')+slope**2)
        assert t>=slope and rad+(t-slope)*e0<1
        assert rad+(t+slope)*e0+1<f('2.18')
    assert 1/ell>2*f('2.18')+4/lo
    assert (hi+1/(4*(x-f('.5')/lo)))*f('4.57')**2 < 79
    assert x-79*e0**2>f('.73')
    assert bins*(f('2.68')-f('2.30'))>hi*f('4.57')
    assert max(2*f('2.30')*f('2.68'),4*f('2.68')**3/(27*f('.38')))<f('12.4')
    assert (x-79*e0**2)/(f('12.4')*e0**2)-hi>bins
    cost = (hi+hi**2/bins+(1+hi/bins)**2/(4*(x-f('.5')/lo)))*f('2.25')
    assert cost<next_k
    print('grouping step',float(step),'K upper',float(cost))


def shortage():
    e0, a = f('.0342'), f('.9986')
    assert (1+e0**3)/a+f('2.60')*f('4.57')*e0**2/f('1.48')**2 < f('1.019')
    assert 8*(1-1/f('2.038')) < f('1.605')**3
    assert max(f('1.48')*e0, f('1.605')*e0/(1+f('1.605')*e0)) < f('.07')
    assert f('1.605')*f('.93')>f('1.48')
    assert f('1.605')*f('.93')/(1-2*f('.07')/a) < f('1.74')
    assert f('1.74')**2/(f('2.68')-f('1.74')) < f('3.48')
    assert f('3.48')*f('2.60')*(f('1.605')+f('2.68'))*e0**2/a**2 < f('.112')
    assert 4*f('.07')/a < f('.5')
    assert 8*f('.07')/a*(1+f('1.74')*e0/a) < f('.69')
    assert f('.07')/a<f('.071') and f('1.74')*e0/a<f('.082')
    assert max(f('.071')/f('.929'), f('.082')/f('1.082'))**2 < f('.006')
    assert 2*f('.112')/(f('.69')*f('.929')) < f('.35')
    c = Q(778)/f('.69')
    assert c-f('3.9')*up(c) > 10
    assert c-10*up(c)>778


E, X, A = map(f, ('.0342','.935','.9986'))


def peak_entry():
    assert 2*f('1.89')/A < f('3.79')
    assert f('1.51')*E<f('.052')
    assert f('1.51')*(3-2*f('.052'))/(1+2*f('.052'))>f('3.79')
    assert 2*(1+2*f('.052'))/(3-2*f('.052'))<f('.81')
    assert f('1.5')/(2-2*f('1.89')*E/A) < f('.85')
    assert f('.49')**3*(2*(1+f('4.60')*E))**2 < X-79*E**2
    assert 79*E**2/(X-79*E**2)<f('.25')
    a = 2*f('.052')/(1-2*f('.052'))
    assert a*(1+a)<Q(1,4)
    assert Q(4,3)<f('1.334') and 4<f('1.334')+2*f('1.335')
    assert f('.75')-f('.78')/4>f('.50')



def one_box(pmin,pmax,K):
    lo,hi = f('.49'), f('1.51')   # Z
    qlo,qhi = pmin**2, f('.81')
    L = min(f('.25'), K*E**2/lo)
    for _ in range(3):
        b = min(f('.052'), E*hi)
        ratio_lo = 2*A/(1+max(0,2-4*pmin)*b)
        ratio_hi = 2/(1+min(0,2-4*pmax)*b)
        assert 0 < ratio_lo <= ratio_hi
        assert 3-2*b-2*pmax > 0
        qhi = min(qhi, (1+(2-4*pmax)*b)/(3-2*b-2*pmax))
        if qhi <= pmin**2 or qhi < qlo:
            return
        m = min(max(Q(1,2),qlo),qhi)
        xi = up(L*m*(1-m))
        qlo,qhi = max(qlo,pmin-xi), min(qhi,pmax+xi)
        if qhi <= pmin**2 or qhi < qlo:
            return
        M = 1-pmin**2/qhi
        assert M>0
        # x=Zw^2(1-p^2/q)+(x-J), x-J <= L Zw^2.
        lo = max(lo,root(X/((M+L)*ratio_hi**2),3))
        hi = min(hi,up((1-qlo)/((1-pmax)*ratio_lo)**2,3))
        if hi < lo:
            return
        L = min(L,K*E**2/lo)
    # Each quantity below is an enclosure. It does not depend on convergence.
    alpha = 2*b/(1-2*b)
    wlo, whi = lo*ratio_lo, hi*ratio_hi
    ell = up((f('1.334')+f('2.67')*up(L))*L)
    Tq = qhi*(1+ell)
    assert Tq<1 and ell<1 and alpha*ell<1
    Flo = 1-pmax-ell/(2*(1-alpha*ell))
    Fhi = 1-pmin+ell/2
    assert 0<Flo<=Fhi
    # F/(1-q') >= 1 - ((1-q)/(1-q') |l| + alpha*l²/(1-alpha*l)/(1-q'))/2
    div = 1-((1+qhi*ell/(1-Tq))*ell+alpha*ell**2/(1-alpha*ell)/(1-Tq))/2
    assert div>0
    lam = (1+ell)/(2*div*(1-alpha*ell)**2)
    assert X-K*(E*whi)**2 > 0
    hmin = (X-K*(E*whi)**2)/M * Flo*(1-ell)**2/(2*(1+alpha*ell)**2)
    invn = qhi/lo
    Rextra = K*(E*whi)**2 * (2*qhi*up(f('.18')*L)
                +(4*pmax-1+up((4*pmax-1)**2+f('.18')))/2)
    def center_norm(allow):
        return E*up(invn + (whi*max(pmax,1-pmin+allow))**2)
    allowance = {f('7.1'):f('.32'),f('2.8'):f('.18'),f('1.36'):f('.15'),f(1):f('.185')}[K]
    return dict(zmin=lo,l=ell,L=L,alpha=alpha,Tq=Tq,invn=invn,
        smallmass=Tq+f('4.91')*invn*(L+E**3),k=3*E*hi,
        Smin=lo*(1-ell),Smax=hi*(1+ell),scale=E**2*(hi*(1+ell))**2*(1-qlo*(1-ell)),
        w=whi,r=whi*pmax,bmin=wlo*Flo,bmax=whi*Fhi,lam=lam,hmin=hmin,
        Rextra=Rextra, D=4*L/(1-ell)**2, g=center_norm(allowance), gc=center_norm(f('.185')))


def enclose(K):
    N = 420
    rows = []
    assert f('.85')*N == 357
    for i in range(357):
        values = one_box(Q(i,N), Q(i+1,N), K)
        if values is not None:
            rows.append(values)
    assert rows
    return {key: (min if key.endswith('min') else max)(row[key] for row in rows)
            for key in rows[0]}, len(rows)


def contraction():
    n = f('.84')/E**2
    assert f('.52')/E**2>440
    assert f('.02')*n>f('4.5')+f('.265') and f('.27')*n>190
    assert f('4.57')/A < f('4.91')
    assert f('1.89')*E < f('.065') and E*up(f('.68')+f('1.89')**2)<f('.071')
    assert f('.096')*f('1.065')<Q(1,2)
    assert (1-f('.32'))*440>299
    steps = [
        ('7.1','.047','4.19','.060','.050','.32','2.76','2.8','.997'),
        ('2.8','.070','3.45','.0535','.016','.18','1.34','1.36','.997'),
        ('1.36','.074','3.35','.052','.008','.15','.985','1','.994')]
    assert steps[0][0]=='7.1' and steps[-1][7]=='1'
    assert all(left[7]==right[0] for left, right in zip(steps,steps[1:]))
    for row in steps:
        K,F,P,g,R,H,bound,next_k,offset = map(f,row)
        assert H == {f('7.1'):f('.32'),f('2.8'):f('.18'),f('1.36'):f('.15')}[K]
        a,count = enclose(K)
        assert a['zmin']>f('.60') and a['Smin']>f('.52')
        assert a['smallmass']<f('.71') and a['invn']<f('.68')
        assert a['w']<f('1.91') and a['r']<f('1.24')
        assert a['k']<f('.096') and a['l']<f('.15') and a['alpha']<f('.070')
        assert a['g']<g and a['Rextra']<R
        L = f('.00191')*K
        assert a['L']<L
        bl,bh = up(L/(f('.75')*F)),up(L/(f('.50')*F))
        assert bh<f('.78') and bl/2<H
        D = up(Q(10,3)*L/F)/(2*(1-f('.07')*bh)**2)
        W = up(((1+bl/4)**2/f('.75')+2)*L/F)
        U = 1+bl/2
        lo,hi = P-f('.17'), P+f('.10')
        assert P**2/299 < f('.07') and lo < f('4.5')
        frac = 2*F+Q(2,25000)+hi*E**2/((1-bl)*f('.60'))
        assert frac < f('.16') and frac+R < f('.17')
        assert f('1.065')*(frac+up(4*frac*L))/f('.85')<f('.32')
        high = f('1.24')+hi*D*f('1.91')/190
        assert high<f('2.68') and E*up(f('.68')+high**2)<g
        new_K = P*W/2 + (hi*D)**2/190 + (U+hi*D/190)**2/(4*(X-f('.5')/lo))
        assert new_K < bound < next_k
        real = g*(1+f('2.80')/f('.765')+f('3.25')*up(1+f('.17')/f('.765'))) + radius(lo,X)
        assert real < offset < 1 and 1/f('.133')>4+4/lo
        print('K / boxes / f0+R / next K / real', float(K), count,
              *(round(float(v),9) for v in (frac+R,new_K,real)))


def middle_input():
    a,count = enclose(Q(1))
    assert a['Smin']>f('.583') and a['Smax']<f('.89')
    assert a['bmin']>f('.665') and a['bmax']<f('1.335')
    assert a['Tq']<f('.58') and a['k']<f('.088')
    assert a['hmin']>f('.383') and a['lam']<f('.544')
    assert a['scale']<f('.000552')
    assert a['L']<f('.00191') and a['l']<f('.053')
    assert a['Rextra']<f('.005') and a['D']<f('.0085') and a['gc']<f('.053')
    assert a['invn'] < f('.68') and a['r'] < f('1.24')
    assert f('.583')/E**2>498 and f('.89')*E<f('.0305')
    assert f('.0085') < f('.093')**2
    assert a['alpha'] < f('.070')
    print('K=1 / boxes',count)
    print(' '.join(k+'='+str(round(float(v),9)) for k,v in a.items()))


if __name__ == '__main__':
    print('shortage tail', float(shortage_tails()))
    projection_and_signs()
    first_steps()
    shortage()
    peak_entry()
    contraction()
    middle_input()
    print('PASS front and three contractions.')
