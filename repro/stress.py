from itertools import combinations
from collections import Counter
from pathlib import Path
from math import ceil
import numpy as np, json
from scipy.special import logsumexp
def layout(n,k):
    sparse=2*k<n
    m=n+(not sparse and n%2==0)
    if sparse:
        edges={tuple(sorted((i,(i+t)%n))) for i in range(n) for t in range(1,k+1)}
        edges.remove((0,1))
    else: edges=set(combinations(range(m),2))
    adj=[set() for _ in range(m)]
    for i,j in edges:adj[i].add(j);adj[j].add(i)
    path=[];stack=[n if m>n else 0]
    while stack:
        i=stack[-1]
        if adj[i]:
            j=min(adj[i]);adj[i].remove(j);adj[j].remove(i);stack.append(j)
        else:path.append(stack.pop())
    assert len(path)==len(edges)+1
    counts=Counter(i for i in path if i<n)
    assert len(counts)==n and max(counts.values())<=k
    if sparse:assert min(counts.values())==k
    pairs=[tuple(sorted((i,j))) for i,j in zip(path,path[1:]) if i<n and j<n]
    assert len(pairs)==len(set(pairs))==min(n*k-1,n*(n-1)//2)
    checks=0
    if not sparse:
        for labels in ([i%2 for i in range(n)],[i//2 for i in range(n)], [int(i>0) for i in range(n)]):
            if len(set(labels))<2:continue
            a=[(i,j) for i,j in pairs if labels[i]!=labels[j]]
            assert sorted(a)==[(i,j) for i,j in combinations(range(n),2) if labels[i]!=labels[j]]
            checks+=1
    return checks

def prefix(mu,logA,sig,parts,points=17):
    n=len(mu)
    starts=parts[:-1]
    b=np.searchsorted(mu,starts,side='right')
    tau=np.linspace(starts,parts[1:],points).T
    ell=logA-0.5*((tau[...,None]-mu)/sig)**2

    sums=np.logaddexp.accumulate(ell,axis=2)
    M=len(starts)
    dp=np.zeros((M,n))
    for j in range(1,M):
        for count in np.unique(b[:j]):
            if count==0:continue

            prev=dp[:j,:count][b[:j]==count].max(axis=0)
            score=np.exp(ell[j,:,:count]-sums[j,:,count-1,None]).max(axis=0)
            dp[j,:count]=np.maximum(dp[j,:count],prev+score)
    P=dp.max(axis=0).sum()
    assert P<=M+3*(n-1)+1e-9
    return dict(n=n,M=M,P=float(P),fraction=float(P/(M+3*(n-1))))
def main():
    graphs=ties=0
    for n in range(2,65):
        for k in range(1,ceil(n/2)+2):
            ties+=layout(n,k); graphs+=1
    rng=np.random.default_rng(20261209)
    tests=[]
    for n in (2,3,4,8,16,32):
        for case in range(24):
            mu=np.sort(rng.uniform(-4,4,n))
            if case%4==0:mu=np.round(mu)
            if case%4==1:mu[:]=0
            sig=np.exp(rng.uniform(-3,1.5,n))
            if case%4==2:sig[:]=1
            logA=rng.uniform(-20,20,n)
            parts=np.unique(np.r_[-5.,mu,rng.uniform(-5,5,2*n),5.])
            for reflected in (False,True):
                if reflected: t=prefix(-mu[::-1],logA[::-1],sig[::-1],-parts[::-1])
                else:t=prefix(mu,logA,sig,parts)
                tests.append(dict(case=case,reflected=reflected,**t))
    example=prefix(np.array([0.,1.,2.]),np.array([0.,7.,14.]),np.full(3,1/np.sqrt(2)),np.arange(4.))
    assert example['P']>1.99998
    out=dict(seed=20261209,layouts=graphs,relabellings=ties,prefix_instances=len(tests),
             max_fraction=max(x['fraction'] for x in tests),example=example,details=tests)
    print({k:v for k,v in out.items() if k!='details'})
    Path(__file__).with_name('stress.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
