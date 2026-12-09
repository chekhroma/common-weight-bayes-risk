from pathlib import Path
import json, math
import numpy as np
from fractions import Fraction as Q
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
D=Path(__file__).resolve().parent
def load(name): return json.loads((D/name).read_text(encoding='utf8'))['results']
def sample(delta,order):
    c=np.array([0.,2/3,5/6])
    R=7/54
    x,y=roots_legendre(order)
    cut=12+delta/2
    ends=np.linspace(-cut,cut,33)
    t=(ends[:-1,None]+np.diff(ends)[:,None]*(x+1)/2).ravel()
    wt=(np.diff(ends)[:,None]*y/2).ravel()
    p=np.exp(-.5*(t+delta/2)**2)/math.sqrt(2*math.pi)
    q=np.exp(-.5*(t-delta/2)**2)/math.sqrt(2*math.pi)
    w=np.column_stack(((p+2*q)/9,p/3,q/3))
    assert max(abs(w.T@wt-1/3))<5e-14
    m=(w@c)/w.sum(axis=1)
    risk=wt@(w@(c-.5)**2)
    assert np.max(abs(m-.5))<1e-14 and abs(risk-R)<1e-14
    pairs=[float((c[i]-c[j])**2*(wt@(w[:,i]*w[:,j]/(w[:,i]+w[:,j])))/R)
           for i,j in [(0,1),(0,2),(1,2)]]
    def objective(u,full=False):
        d=np.array([-1.5+.3*u,1.5*(1-u),1.2*u])
        assert abs(d.sum())<1e-14 and abs(d@c-1)<1e-14
        F=1/np.sum(d**2/w,axis=1)
        z=wt@F
        if not full: return float(z/R)
        g=F/z
        a=1/np.sum((wt*g**2)[:,None]/w,axis=0)
        v=a@(c-(a@c)/a.sum())**2
        return float(z/R),float(v/R)
    return objective,pairs

def main():
    ans=[];delta_max=0
    for a,b in zip(load('enclosures.json'),load('fine.json'),strict=True):
        assert a['delta']==b['delta']
        L,U=float(b['lower']),float(b['upper'])
        assert max(L,float(a['lower']))<=min(U,float(a['upper']))
        assert Q(b['upper'])-Q(b['lower'])<Q(1,10**6)
        assert max(Q(a['pair_lower']),Q(b['pair_lower'])) <= min(Q(a['pair_upper']),Q(b['pair_upper']))
        assert Q(b['pair_upper'])-Q(b['pair_lower'])<Q(1,10**6)
        delta=float(Q(b['delta']));u0=float(Q(b['witness']))
        f,pairs=sample(delta,96)
        f2,pairs2=sample(delta,192)

        knots=np.unique(np.r_[np.linspace(0,1,21),10.**np.arange(-13.,-1.),1-10.**np.arange(-13.,-1.),u0])
        test=[*knots]
        for l,r in zip(knots[:-1],knots[1:]):
            if r-l>1e-10:
                test.append(minimize_scalar(lambda v:-f(v),bounds=(l,r),method='bounded',options={'xatol':1e-14}).x)
        u=max(test,key=f)
        wv,wp=f2(u0,True)
        dual,primal=f2(u,True)
        delta_max=max(delta_max,abs(f(u)-dual),abs(f(u0)-wv),max(abs(i-j) for i,j in zip(pairs,pairs2)))
        assert L-1e-10<=wv<=wp+1e-11 and wp<=U+1e-10
        assert L-1e-10<=dual<=primal+1e-11 and primal<=U+1e-10
        assert max(pairs)<=U+1e-10
        assert float(b['pair_lower']) <= max(pairs) <= float(b['pair_upper'])
        print(delta,'dual', '%.10f'%dual, 'primal','%.10f'%primal, 'pair','%.10f'%max(pairs), 'witness', '%.10f'%wv)
        ans.append(dict(delta=delta,dual=dual,primal=primal,grid_and_local_u=u,
                         witness_dual=wv,witness_primal=wp,pairs=pairs,best_pair=max(pairs),
                         certified_lower=b['lower'],certified_upper=b['upper'],
                         pair_lower=b['pair_lower'],pair_upper=b['pair_upper']))
    assert len(ans)==8 and delta_max<1e-11
    assert all(Q(b['certified_upper'])<Q(a['certified_lower']) for a,b in zip(ans,ans[1:]))
    print('max order difference',delta_max)
    (D/'direct.json').write_text(json.dumps(dict(orders=[96,192],max_difference=delta_max,results=ans),indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main()
