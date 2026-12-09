import json
from math import factorial
from pathlib import Path
from itertools import combinations

def enumerate_masks(r,s,k):

    n=r+s; left=(1<<r)-1; right=((1<<s)-1)<<r
    M=[x for x in range(1,1<<n) if (x&left) and (x&right)]
    M.sort(key=lambda m:(m.bit_count(),m))
    ids=[tuple(i for i in range(n) if (x>>i)&1) for x in M]
    rem=[k]*n; edges=[]; seen=0; highest=0; trace=0; pairwise=0; maxpair=0

    def dfs(start,hit,linear):
        nonlocal seen,highest,trace,pairwise,maxpair
        if hit==(1<<n)-1:
            seen+=1;highest=max(highest,len(edges))
            if linear: pairwise+=1; maxpair=max(maxpair,len(edges))

            if len(edges)>r*s: trace+=1
        if sum(rem[:r])==0 or sum(rem[r:])==0:return
        for j in range(start,len(M)):
            vs=ids[j]
            if any(rem[i]==0 for i in vs):continue
            for i in vs:rem[i]-=1
            m=M[j]
            ok=linear and all((m&x).bit_count()<=1 for x in edges)
            edges.append(m)
            dfs(j,hit|m,ok)
            edges.pop()
            for i in vs:rem[i]+=1
    dfs(0,0,True)
    assert highest==k*min(r,s)
    assert maxpair==min(r*s,k*min(r,s))
    return dict(r=r,s=s,k=k,count=seen,over_rs=trace,linear=pairwise,max_shapes=highest,max_linear=maxpair)

def main():
    ans=[]
    for r in range(1,4):
        for s in range(r,5):
            for k in range(1,4):
                if k==3 and (r>=3 or s>3): continue
                ans.append(enumerate_masks(r,s,k))
    for k in [4,5,6]:ans.append(enumerate_masks(1,3,k))

    for n in range(2,121):
        for k in range(1,n+3):
            best=max(min(i*(n-i),k*i,k*(n-i)) for i in range(1,n))
            assert best==(n//2)*min(k,(n+1)//2)
    summary=dict(grid=len(ans),covered_patterns=sum(x['count'] for x in ans),
        pairwise_intersection_le_1=sum(x['linear'] for x in ans),patterns_over_rs=sum(x['over_rs'] for x in ans),
        checked_binary_splits_max_n=120,cases=ans)
    print({k:v for k,v in summary.items() if k!='cases'})
    Path(__file__).with_name('masks.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
