"""Top branch only. Outward integer interval arithmetic."""
from interval48 import I,S,first
from collections import Counter
if not __debug__:raise RuntimeError()
def Q(i,j=1):
    return I(i*S//j,-(-i*S//j))
def pos(x):return I(max(0,x.a),max(0,x.b))
def sq(x):
    if x.a>=0 or x.b<=0:return x*x
    return I(0,(max(-x.a,x.b)**2+S-1)//S)
def cut_gap(y,v,tau):
    """Scaled difference of adjacent terminal knots for k>=4."""
    l=1-y
    n=1-y*v
    g1=pos(1-3*v).sqrt()
    # Both factors (d-1)/d and (d-2)/d come from the child denominator.
    return 2*(tau+(l*(l+y*v)*(1-2*v)).sqrt()/(n*((1-v).sqrt()+g1)))/(1-2*y*v)
def runbox(y,v,w):
    l=1-y
    if (y*v).b*25000<S or (y*v*1000-l).a>0:return "outside"
    if (y*v*1001).a>S:return "outside"
    n=1-y*v
    b0=2+v*first(y,v)
    b=b0+v*w/l
    m=1-y*b;p=l*m
    t=3*(8-w)/Q(80)
    R=n*m+y*v*t
    F=1+l*b0
    a2=v/(y*l)
    a=a2.sqrt()
    slope=a/Q(360).sqrt()
    lift=(a2/Q(10)).minimum(pos(4*a2/Q(15)-F*slope))
    ff=3*w*(16-w)/Q(80)
    B=lift-v*ff
    if (p*t-y*B-y*(1-v)/n).b<0:return "swap"
    U=(1-v)*b-v*((1+l*b)*t+B)
    P=t*((1-v)*(y*l*b*b+2*p*b)-v*p*t)+(R-v*p)*B
    if P.a<=0:return None
    if U.b<0:return 'U'
    L0=cut_gap(y,v,l*(1-y*b0))
    L=L0+w
    gain=I(0,0)
    if (F*slope-a2/Q(6)).b>0 and (4*a2/Q(15)-(F-v*L0)*slope).b>0:
        gain=slope*L0
    f=(1-v)*(1-2*y*v)/l
    h=f+3*(1-v)/Q(80)
    Z=2*(1-v)*m+t
    x=f*L-Z+3*(1-v)/(10*n)
    if x.a<=0:return None
    M=1-v+v*(p*t-y*B)
    e=3*(1-v)/Q(80)
    o=3*(1-v)/(10*n)
    h0=Z-o
    d0=v-2*y+v*y*y
    Xmp=-y*(1-v)*m+t*(l-v*y*(2-y)+l*d0*b*(2-y*b))+v*(1+y)*p*t*t+(d0*m-(1+y)*y*v*t)*B
    Ab=(1-v)*((1+2*l*v)/n+2*l*b*(2-y*b))
    BY=l/n*(-1-v+2*v*(y-v))+2*l*b*(2-y*b)*(y-v)
    F1=gain+(w*((-3*(e+v*f)/Q(80))*w+3*(e+v*f*l/n)/Q(5)+2*e*(f*L0-Z))+L0*(e*(f*L0-2*Z)-2*f*o)-sq(h0))/h
    A=Ab+v*F1
    AY=BY+(1+v)*F1+3*p*t-y*B+(2*(e*L+h0)*R-M+y*U/Q(2))/h
    if A.a>0 and (A*Xmp+AY*P).b<0:return 'moment'
    return None

def run():
    counts=Counter()
    def part(y,v,w,depth):
        name=runbox(y,v,w)
        if name:
            counts[name]+=1
            return
        if depth>75:raise ArithmeticError(y,v,w,counts)
        box=(y,v,w)
        idx=max(range(3),key=lambda i:(box[i].b-box[i].a)*[130,60,1][i])
        for new in box[idx].split():
            part(*box[:idx],new,*box[idx+1:],depth+1)
    y=I(S//12500,Q(3,50).b)
    v=I(S//1500,Q(1,4).b)
    part(y,v,I(0,8*S),0)
    print("k >= 4",counts,flush=True)
if __name__=='__main__':run()
