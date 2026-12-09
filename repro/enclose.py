from flint import arb as A, ctx
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from time import perf_counter
import argparse, json, flint, platform

def aq(q):
    q=Q(q)
    return A(q.numerator)/q.denominator

def decimal_out(z,upper,digits=9):
    scale=10**digits
    z=z*scale
    a=z.upper().ceil() if upper else z.lower().floor()
    k=int(a.unique_fmpz())
    return '%d.%0*d'%(k//scale,digits,k%scale)

def cells(delta,res):

    d=aq(delta)
    n=int((8+delta/2)*res)
    assert n==(8+delta/2)*res
    rt=A(2).sqrt()
    @lru_cache(None)
    def cdf(j):
        return (-A(j)/(res*rt)).erfc()/2
    shift=int(delta*res/2)
    def B(x):
        return x*(1-x)*(5-x)/(2-x)
    X=[5/(5+2*(-d*A(j)/res).exp()) for j in range(-n,n+1)]
    ends=[A(0) for _ in X]
    data=[]
    for j in range(-n,n):
        pa=2*(cdf(j+1+shift)-cdf(j+shift))/7
        pb=5*(cdf(j+1-shift)-cdf(j-shift))/7
        mass=pa+pb
        x=pb/mass
        l,r=X[j+n],X[j+n+1]
        assert 0<l and l<x and x<r and r<1 and mass>0
        ends[j+n]+=mass*(r-x)/(r-l)
        ends[j+n+1]+=mass*(x-l)/(r-l)
        data.append((mass,x,B(x)))
    tail=(2*(cdf(-n+shift)+cdf(-n-shift))+5*(cdf(-n-shift)+cdf(-n+shift)))/7
    assert tail>0 and tail<A(2)/10**15
    assert (sum(ends)+tail).contains(1)
    assert (sum(w for w,x,b in data)+tail).contains(1)
    return data,[(w,x,B(x)) for w,x in zip(ends,X)],tail

def value(data,u):

    return sum(w*b/(b+(u-x)**2) for w,x,b in data)

def enclose(delta,res,tol,precision):
    t0=perf_counter()
    ctx.prec=precision
    nodes,chord,tail=cells(delta,res)
    eps=aq(tol)
    best=A(0); witness=Q(0); leaves=0
    @lru_cache(None)
    def endpoint(z):
        nonlocal best,witness
        u=aq(z)
        v=value(chord,u).lower()
        if v>best: best,witness=v,z
        return value(nodes,u).upper()
    @lru_cache(None)
    def curvature(width):
        h=aq(width)**2/4

        return sum(w*(h/b if h<b else A(1)) for w,x,b in nodes).upper()
    def bound(l,r):
        L,R=endpoint(l),endpoint(r)
        sec=max(L,R)+curvature(r-l)

        a,b=aq(l),aq(r)
        top=A(0)
        for w,x,B in nodes:
            if x<a: top+=w*B/(B+(a-x)**2)
            elif x>b: top+=w*B/(B+(b-x)**2)
            else: top+=w
        return (min(top.upper(),sec.upper())+tail).upper()

    endpoint(Q(5,7)); endpoint(Q(1)); endpoint(Q(0))
    pair_lo=max(value(chord,A(i)).lower() for i in (0,1))
    pair_hi=(max(endpoint(Q(0)),endpoint(Q(1)))+tail).upper()
    assert 0 < pair_lo <= pair_hi <= 1
    work=[(Q(0),Q(1),A(1))]; hi=A(0); maxdepth=0
    while work:

        j=max(range(len(work)),key=lambda i:float(work[i][2]))
        a,b,up=work.pop(j)
        depth=(b-a).denominator.bit_length()-1
        maxdepth=max(maxdepth,depth)
        if up<=best+eps:
            hi=max(hi,up);leaves+=1
            continue
        if depth>=95 or leaves>20000:
            raise ArithmeticError("Refine the spatial mesh or raise precision")
        m=(a+b)/2
        endpoint(m)
        if endpoint(m)+tail > best+eps and depth>35:
            raise ArithmeticError("Refine the spatial mesh")
        for l,r in [(a,m),(m,b)]:work.append((l,r,bound(l,r)))
    assert best>aq(Q(5,7)) and hi>=best and hi-best<=eps
    cert=dict(delta=str(delta),resolution=res,cells=len(nodes),precision=ctx.prec,
              lower=decimal_out(best,False),upper=decimal_out(hi,True),
              pair_lower=decimal_out(pair_lo,False),pair_upper=decimal_out(pair_hi,True),
              gap_bound=decimal_out(hi-best,True,12),witness=str(witness),
              leaf_intervals=leaves,max_depth=maxdepth,tail_upper=decimal_out(tail,True,20))
    print(delta, res, cert['lower'],cert['upper'],witness,leaves,maxdepth,round(perf_counter()-t0,2),'s',flush=True)
    return cert
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--res',type=int,default=128)
    parser.add_argument('--precision',type=int,default=320)
    parser.add_argument('--tol',type=str,default='1/100000')
    parser.add_argument('--delta',nargs='+',default=['1/2','1','2','3','4','6','8','10'])
    parser.add_argument('--file',default='enclosures.json')
    a=parser.parse_args()
    out=[]
    for d in a.delta:
        out.append(enclose(Q(d),a.res,Q(a.tol),a.precision))
    data=dict(python=platform.python_version(),python_flint=flint.__version__,tolerance=a.tol,results=out)
    Path(__file__).with_name(a.file).write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
if __name__=='__main__': main()
