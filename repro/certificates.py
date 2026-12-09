from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from pathlib import Path
from math import factorial
import json

def V(p,c):
    z=sum(p[i]*c[i] for i in p)/sum(p.values())
    return sum(v*(c[i]-z)**2 for i,v in p.items())

def blocks(c,h,k):

    low=[i for i,x in enumerate(c) if x<h]
    high=[i for i,x in enumerate(c) if x>h]
    if len(low)>len(high):low,high=high,low
    assert low and high
    deg=Counter(); E=[]
    for i in low:
        for j in sorted(high,key=lambda z:(deg[z],z))[:min(k,len(high))]:
            E.append([i,j]);deg[j]+=1
        assert max(deg[j] for j in high)-min(deg[j] for j in high)<=1
    unused=[j for j in high if not deg[j]]
    for t,j in enumerate(unused):E[t%len(E)].append(j)
    P=[]
    for e in E:
        i=e[0];u=abs(c[i]-h);p={i:Q(0)}
        wt=Q(1,len(e)-1)
        for j in e[1:]:
            v=abs(c[j]-h)
            p[i]+=wt/(u*(u+v));p[j]=wt/(v*(u+v))
        P.append(p)
    for i,x in enumerate(c):
        if x==h:P[0][i]=Q(1)
    return P

def verify(c,h,k,P):
    n=len(c)
    deg=Counter(i for p in P for i in p)
    assert all(1<=deg[i]<=k for i in range(n))
    assert all(len(a.keys()&b.keys())<=1 for a,b in combinations(P,2))
    vals=[]
    for p in P:
        assert all(v>0 for v in p.values())
        assert sum((c[i]-h)*p[i] for i in p)==0
        vals.append(V(p,c))
    return sum(sum(p.values()) for p in P),sum(vals),max(vals)

def bound(c,h,k,P,D=8):
    W,R,M=verify(c,h,k,P)

    x=Q(D**2,2);base=sum(x**j/factorial(j) for j in range(101))
    excess=8*W/(R*D*Q(12,5)*base)
    return W,R/W,M/R,excess

def grid():
    A=0;isol=0;nblk=0
    for r in range(1,10):
        for s in range(1,13):
            for k in sorted({1,2,3,max(r,s),max(r,s)+1}):
                for mode in range(3):
                    h=Q(1,2) if mode==0 else Q(2,5)
                    if mode==0:c=[Q(0)]*r+[Q(1)]*s
                    elif mode==1:
                        c=[h-Q(1,10**(1+i)) for i in range(r)]
                        c.extend(h+Q(1,10**(1+i)) for i in range(s))
                        c+=[h,h]
                    else:
                        c=[h*(Q(i,r)) for i in range(r)]
                        c.extend(h+(1-h)*Q(j+1,s) for j in range(s))
                        c+=[h]
                    ps=blocks(c,h,k);W,R,M=verify(c,h,k,ps)
                    L=min(r*s,r*k,s*k)
                    assert R==L==len(ps) and M==1 and 0<R/W<=Q(1,4)
                    A+=1;isol+=L<max(r,s);nblk+=L
    return dict(examples=A,blocks=nblk,below_cover=isol)

def special():
    h=Q(1,2)
    T=[('four_distinct',[Q(0),Q(1,3),Q(2,3),Q(1)],2),
       ('four_binary',[Q(0),Q(0),Q(1),Q(1)],2),
       ('neutral_and_surplus',[Q(0),Q(1,4),h,Q(2,3),Q(3,4),Q(5,6),Q(9,10),Q(1)],2),
       ('edge_case',[Q(0),Q(1),Q(1),h],1),
       ('fixed_equal_priors',[Q(0),Q(2,3),Q(5,6)],2)]
    out=[]
    for name,c,k in T:
        ps=blocks(c,h,k)
        if name=='fixed_equal_priors':
            ps=[{0:Q(1,9),1:Q(1,3)},{0:Q(2,9),2:Q(1,3)}]
            assert all(sum(p.get(i,0) for p in ps)==Q(1,3) for i in range(3))
        W,R,lo,ex=bound(c,h,k,ps)
        if name=='fixed_equal_priors':
            assert (W,R,lo)==(1,Q(7,54),Q(5,7)) and ex<Q(41,10**15)
        if name=='four_distinct':
            assert (W,R,lo)==(64,Q(1,16),Q(1,4)) and ex<Q(85,10**15)
        if name=='four_binary':
            assert (W,R,lo)==(16,Q(1,4),Q(1,4)) and ex<Q(22,10**15)
        print(name,W,R,lo,float(ex))
        out.append(dict(name=name,D=8,k=k,h=str(h),labels=list(map(str,c)),centres=[24*j for j in range(len(ps))],
                        unnormalized_columns=[{str(i):str(v) for i,v in p.items()} for p in ps],
                        total_mass=str(W),normalized_R=str(R),ratio_lower=str(lo),excess_upper_exact=str(ex),
                        excess_for_display=float(ex)))
    return out
if __name__=='__main__':
    g=grid();print(g);g['witnesses']=special()
    Path(__file__).with_name('certified.json').write_text(json.dumps(g,indent=2)+'\n',encoding='utf8')
