from pathlib import Path
from collections import Counter
from itertools import combinations
import json, math as m, sys
import numpy as np
import scipy
from scipy.special import logsumexp, roots_legendre
P=m.pi
def pair(a,b,x,y,delta):

    alpha=x/(x+y)
    lam=x*y/(x+y)
    J=lam*P/m.sin(P*alpha)*(a/x)**alpha*(b/y)**(1-alpha)
    return J,delta**2*J,(a*x*x+b*y*y)/(min(x,y)**2*J)

def instance(n,k,rows,mode):
    ids=[v for r in rows for v in r]
    assert Counter(ids)==Counter({i:k for i in range(n)})
    N=len(ids)
    c=np.arange(n,dtype=float)/(n-1)
    if mode=='ties':c=np.array([0.,0.,1.,1.])
    if mode=='equal':
        p=np.ones(N)/N;s=np.ones(N)
    else:
        p=np.arange(1.,N+1);p/=p.sum()
        s=np.resize([1.,.8,1.4,1.1,.9,1.6,1.2,1.5],N)
    edges={}
    uv=set()
    j=0
    for r in rows:
        for i,l in zip(r,r[1:]):
            if c[i]!=c[l]:
                e=tuple(sorted((i,l)))
                assert e not in uv
                uv.add(e)
                edges[j]=pair(p[j],p[j+1],s[j],s[j+1],abs(c[i]-c[l]))
            j+=1
        j+=1
    q=sum(c[i]!=c[l] for i,l in combinations(range(n),2))
    assert len(uv)==min(n*k-1,q)
    assert 2*k<n or len(uv)==q
    return np.array(ids),p,s,c,edges,int(q)

def compute(I,H,order):
    ids,p,s,c,E,q=I
    N=len(ids);n=len(c);L=len(E)
    w0=min(w for J,w,B in E.values())
    C=max(B+m.log(w/w0) for J,w,B in E.values())
    gamma=1+min(s)/max(s)

    logK=m.log(w0/H)-.5*H**2-.5*m.log(2*P)
    x=[0.];cells=[]
    for j in range(N-1):
        if j in E:
            h=m.sqrt(H**2+2*m.log(E[j][1]/w0))
            mid=x[-1]+s[j]*h
            x.append(mid+s[j+1]*h)
        else:
            mid=x[-1]+2*max(s)*H
            x.append(mid+2*max(s)*H)
        cells.append((j,x[-2],mid));cells.append((j,mid,x[-1]))
    x=np.asarray(x)

    cells+= [(-1,x[0]-(3*H+16)*max(s),x[0]),(-1,x[-1],x[-1]+(3*H+16)*max(s))]

    refined=[]
    for j,a,b in cells:
        step=min(.48*(b-a),40*max(s)/H)
        ab=[a,a+step,b-step,b]
        refined.extend((j,t,u) for t,u in zip(ab,ab[1:]) if t<u)
    cells=refined
    z,weights=roots_legendre(order)
    mloc={j:0. for j in E}
    R=0.
    for j,a,b in cells:
        t=.5*(a+b)+.5*(b-a)*z
        wg=.5*(b-a)*weights
        f=np.log(p/s)-.5*m.log(2*P)-.5*((t[:,None]-x)/s)**2

        if j in E:
            d=c[ids[j]]-c[ids[j+1]]
            mloc[j]+=float(wg@np.exp(-np.logaddexp(-f[:,j],-f[:,j+1])-logK))*d*d
        tot=logsumexp(f,axis=1)
        groups=[logsumexp(f[:,ids==i],axis=1) for i in range(n)]
        r=np.zeros(order)
        for i,l in combinations(range(n),2):
            if c[i]!=c[l]:
                r+=(c[i]-c[l])**2*np.exp(groups[i]+groups[l]-tot-logK)
        R+=float(wg@r)
    lo=max(mloc.values());M=sum(mloc.values())
    tau=2/(gamma*w0)*m.exp(-.5*(gamma**2-1)*H**2)
    rmin=min(mloc.values());rmax=max(mloc.values())
    assert 1-C/H**2-2e-8<=rmin<=rmax<=1+2e-8
    assert M-2e-8*L<=R<=M+tau+2e-8*L
    return dict(H=H,L=L,q=q,order=order,log_K=logK,min_m_over_K=rmin,max_m_over_K=rmax,R_over_K=R,
        ratio_proxy=lo/R,T_over_K_bound=tau,C=C,
        analytic_upper=(1+4*tau)/(L*(1-C/H**2)) if C<H**2 else None,
        centers=x.tolist(),mass_ratios=list(mloc.values()))

def main():
    cases=[
       (2,1,[[0,1]],'unequal'),
       (3,2,[[0,1,2,0],[1],[2]],'unequal'),
       (4,2,[[0,1,2,3],[2,0,3,1]],'equal'),
       (4,2,[[0,1,2,3],[2,0,3,1]],'unequal'),
       (4,2,[[0,1,2,3],[2,0,3,1]],'ties'),
       (5,3,[[0,1,2,3,4,0,2,4,1,3,0],[1],[2],[3],[4]],'unequal'),
       (6,2,[[0,2,4,0,5,3,1,5,4,3,2,1]],'unequal')]
    out=[];errs=[]
    for n,k,rows,mode in cases:
        I=instance(n,k,rows,mode);a=[]
        for H in [6,12,24,48]:
            u=compute(I,H,192);v=compute(I,H,384)
            err=max(abs(u['R_over_K']-v['R_over_K'])/v['L'],
                    max(abs(i-j) for i,j in zip(u['mass_ratios'],v['mass_ratios'])))
            errs.append(err)
            a.append(v)
        out.append(dict(n=n,k=k,mode=mode,rows=rows,priors=I[1].tolist(),sigmas=I[2].tolist(),labels=I[3].tolist(),runs=a))
        print(n,k,mode,a[-1]['L'],[round(float(t['ratio_proxy']),9) for t in a],round(a[-1]['analytic_upper'],9))
    results=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,max_discrepancy=max(errs),
        experiments=len(errs),info='ratio_proxy is m_max/R, a numerical lower estimate for S/R, not an optimization of S. analytic_upper is the analytic bound evaluated in floating point. Some exponentially tiny tail bounds may round to zero.',cases=out)
    print('max scaled quadrature discrepancy:',max(errs))
    assert max(errs)<1e-8
    Path(__file__).with_name('evidence.json').write_text(json.dumps(results,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__': main()
