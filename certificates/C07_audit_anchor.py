"""Universal anchor reduction, positive root. Integer intervals."""
from collections import Counter
from interval48 import S,I
if not __debug__:raise RuntimeError('enable assertions')

def q(a,b=1):
    return I(a*S//b,-(-a*S//b))
def clip(x):
    return I(max(0,x.a),max(0,x.b))

def box(b,f,t,x=None):
    g=1-b
    if x is None:
        P=2-f
        lam=t
        if (3*t-1-f).b<0:return "empty"
        t=t*P
        x0=1/P
    else:
        if (x*(3-f)-1).a>0 or (t*(1+(1+f)*x)-1-f).b<0:return "empty"
        x0=x
        lam=t*x
        if lam.a>S:return "empty"
        lam=lam.minimum(q(1))
    if (f-b*lam).b<0:return "empty"
    A=clip(f-b*lam)
    gamma=1-b*(1-lam)*x0
    if gamma.a<=0:return None
    K=b*t-f*(1-f)
    if K.a<=0:return None
    D=b*b/gamma
    s=D.sqrt()
    r=(K+D/q(4)).sqrt()
    z=s/q(2)+r
    if x is None:
        G=gamma.sqrt()
        if (r*G-gamma+g).a>0: count=2
        else: count=1
        if (2*g*(P-r/G-count*g/gamma)-D).b<0:return 'mass'
    a=s*A/z
    if (s*z-g*f-g*g/gamma).a>0:return 'easy'
    if (g+a).a<=0:return None
    if (s*z-g*f-g*g/gamma*clip(g-a)/(g+a)).a>0:return 'swap'
    return None

def run(k):
    counts=Counter()
    def visit(bounds,dep=0):
        name=box(*bounds)
        if name:
            counts[name]+=1
            return
        if dep>80:raise ArithmeticError(k,bounds,counts)
        i=max(range(len(bounds)),key=lambda i: (bounds[i].b-bounds[i].a)*[15,5,2 if k==3 else 5,9][i])
        for child in bounds[i].split():
            visit(bounds[:i]+[child]+bounds[i+1:],dep+1)
    bounds=[I(S//2,S),I(0,S)]
    if k==2:bounds.append(I(S//3,S))
    else:bounds.extend([I(2*S//3,13*S//2),I(0,S//2)])
    visit(bounds)
    print("PASS","k=2" if k==2 else "k>=3",counts,flush=True)
if __name__=='__main__':
    run(2)
    run(3)
