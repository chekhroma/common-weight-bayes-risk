from fractions import Fraction as Q
from itertools import combinations
from collections import deque
from random import Random
from pathlib import Path
from scipy.optimize import linprog
import json, sys, scipy

def subsets(n):
    return [a for l in range(1,n+1) for a in combinations(range(n),l)]

def check(u,v,a,b):
    r,s=len(a),len(b)
    assert all(x>0 for x in [*u,*v,*a,*b]) and sum(a)==sum(b)
    R=sum(x*y for x,y in zip(u,a))+sum(x*y for x,y in zip(v,b))
    B=sum(a)
    w=[[x+y for y in v] for x in u]
    t,I,J=max(((sum(a[i] for i in I)+sum(b[j] for j in J)-B)/
               sum(1/w[i][j] for i in I for j in J),I,J)
               for I in subsets(r) for J in subsets(s))
    assert R/(r*s)<=t<=R

    N=r+s+2; src=N-2; sink=N-1
    cap=[[Q(0) for _ in range(N)] for _ in range(N)]
    for i in range(r):
        cap[src][i]=a[i]
        for j in range(s): cap[i][r+j]=t/w[i][j]
    for j in range(s): cap[r+j][sink]=b[j]
    while True:
        prev={src:src};todo=deque([src])
        while todo and sink not in prev:
            z=todo.popleft()
            for y,c in enumerate(cap[z]):
                if c>0 and y not in prev: prev[y]=z;todo.append(y)
        if sink not in prev: break
        z=sink; f=B
        while z!=src:
            y=prev[z];f=min(f,cap[y][z]);z=y
        z=sink
        while z!=src:
            y=prev[z];cap[y][z]-=f;cap[z][y]+=f;z=y
    X=[[cap[r+j][i] for j in range(s)] for i in range(r)]
    assert [sum(row) for row in X]==a and [sum(col) for col in zip(*X)]==b
    assert all(x>=0 for row in X for x in row)
    assert max(X[i][j]*w[i][j] for i in range(r) for j in range(s))==t
    assert sum(X[i][j]*w[i][j] for i in range(r) for j in range(s))==R
    assert sum(sum(row)/ui for row,ui in zip(X,u))+sum(sum(col)/vj for col,vj in zip(zip(*X),v))==1

    ij=[(i,j) for i in range(r) for j in range(s)]
    eq=[[int(i==l) for i,j in ij]+[0] for l in range(r)]
    eq+=[[int(j==l) for i,j in ij]+[0] for l in range(s)]
    ub=[[float(w[i][j])*int(e==(i,j)) for e in ij]+[-1] for i,j in ij]
    sol=linprog([0]*(r*s)+[1],A_ub=ub,b_ub=[0]*(r*s),A_eq=eq,b_eq=list(map(float,a+b)),bounds=(0,None),method='highs')
    assert sol.success
    err=abs(sol.fun/float(R)-float(t/R))
    assert err<1e-8
    return dict(r=r,s=s,u=u,v=v,row=a,column=b,R=R,t=t,ratio=t/R,I=I,J=J,flow=X,LP_ratio=sol.fun/float(R),error=err)

def main():
    rng=Random(20261209);rows=[]
    for r in range(1,5):
        for s in range(1,5):
            for z in range(20):
                u=[Q(rng.randint(1,15),30) for i in range(r)]
                v=[Q(rng.randint(1,15),30) for j in range(s)]
                X=[[(1/(u[i]+v[j]) if z==0 else Q(rng.randint(1,24))) for j in range(s)] for i in range(r)]
                a=list(map(sum,X));b=list(map(sum,zip(*X)))
                W=sum(x/y for x,y in zip(a+b,u+v))
                row=check(u,v,[x/W for x in a],[x/W for x in b])
                if z==0: assert row['ratio']==Q(1,r*s)
                rows.append(row)
    first=check([Q(1,2)],[Q(1,6),Q(1,3)],[Q(1,6)],[Q(1,18),Q(1,9)])
    assert first['ratio']==Q(5,7) and first['R']==Q(7,54)
    second=check([Q(1,2)]*2,[Q(1,2)]*2,[Q(1,20),Q(1,5)],[Q(1,10),Q(3,20)])
    assert second['ratio']==Q(2,5)
    sym=check([Q(1,2),Q(1,6)],[Q(1,6),Q(1,2)],[Q(1,16)]*2,[Q(1,16)]*2)
    assert sym['t']==Q(1,40) and sym['R']==Q(1,12) and sym['ratio']==Q(3,10)
    assert max(Q(2,3)*Q(3,80),Q(1,40),Q(1,3)*Q(1,40))==sym['t']
    assert Q(1,16)/sym['R']==Q(3,4)
    assert Q(2,3)*Q(1,16)/sym['R']==Q(1,2)
    assert 1/sym['ratio']==Q(10,3)
    results=dict(python=sys.version.split()[0],scipy=scipy.__version__,seed=20261209,grid=len(rows),
                 max_error=max(x['error'] for x in rows),examples=[first,second,sym],tests=rows)
    Path(__file__).with_name('transport.json').write_text(json.dumps(results,default=str,indent=1)+'\n',encoding='utf8')
    print("grid",len(rows),"max ratio error",results['max_error'],"examples",first['ratio'],second['ratio'])
if __name__=='__main__':main()
