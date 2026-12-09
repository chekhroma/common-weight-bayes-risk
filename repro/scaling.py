from fractions import Fraction as F
from pathlib import Path
import json,random,platform,os,time,statistics
import numpy as np, scipy
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
def design(n):
    rng=random.Random(20261209+n)
    u=[F(rng.randint(1,20),40) for _ in range(n)]
    v=[F(rng.randint(1,20),40) for _ in range(n)]
    a,b=(n+2)//3,(n+1)//2
    X=[]
    for i in range(n):
        row=[]
        for j in range(n):
            y=F(1) if i<a and j<b else F(rng.randint(1,9),10) if i<a or j<b else F(0)
            row.append(y/(u[i]+v[j]))
        X.append(row)
    A=list(map(sum,X));B=list(map(sum,zip(*X)))
    assert all(x>0 for x in A+B) and sum(A)==sum(B)
    W=sum(t/q for t,q in zip(A+B,u+v))
    R=sum(t*q for t,q in zip(A+B,u+v))
    cap=sum(1/(u[i]+v[j]) for i in range(a) for j in range(b))
    assert sum(A[:a])+sum(B[:b])-sum(A)==cap
    assert max((u[i]+v[j])*X[i][j] for i in range(n) for j in range(n))==1

    return (np.array(u,float),np.array(v,float),np.array(A,float),np.array(B,float)),dict(n=n,variables=n*n+1,cut_rows=a,cut_cols=b,W=str(W),R0=str(R/W),tau=str(1/W),ratio=str(1/R))
def solve(d):
    u,v,A,B=d;n=len(u);N=n*n
    q=np.arange(N); z=np.full(N,N)
    Ae=coo_matrix((np.ones(2*N),(np.r_[q//n,n+q%n],np.r_[q,q])),shape=(2*n,N+1)).tocsr()
    costs=(u[:,None]+v).ravel()
    Au=coo_matrix((np.r_[costs,-np.ones(N)],(np.r_[q,q],np.r_[q,z])),shape=(N,N+1)).tocsr()
    return linprog(np.r_[np.zeros(N),1.],A_ub=Au,b_ub=np.zeros(N),A_eq=Ae,b_eq=np.r_[A,B],bounds=(0,None),method='highs')
def main():
    out=[]
    solve(design(4)[0])
    for n in [8,16,32,64,128]:
        d,rec=design(n);times=[];obj=[];res=[]
        for _ in range(3):
            t=time.perf_counter()
            result=solve(d)
            times.append(time.perf_counter()-t)
            assert result.success
            u,v,A,B=d
            X=result.x[:-1].reshape(n,n)
            obj.append(abs(float(result.fun)-1))
            res.append(max(np.max(abs(X.sum(0)-B)),np.max(abs(X.sum(1)-A)),
                     np.max((u[:,None]+v)*X-result.fun),np.max(-X),0.0))
        assert max(obj)<1e-7 and max(res)<1e-7
        rec.update(times_s=times,median_s=statistics.median(times),max_objective_error=max(obj),max_feasibility_residual=float(max(res)))
        print(n,rec['variables'],rec['median_s'],max(obj),max(res),flush=True)
        out.append(rec)
    data=dict(cpu=platform.processor(),os=platform.system(),architecture=platform.machine(),python=platform.python_version(),
        numpy=np.__version__,scipy=scipy.__version__,seed='20261209+n',results=out)
    Path(__file__).with_name('scaling.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
