"""Exact search, PC-90066. Only the Python standard library is used."""
from itertools import combinations
from fractions import Fraction as Q
from math import comb,isqrt,prod,gcd
from functools import lru_cache
import sys,json
def choose(n,k):return comb(n,k) if 0<=k<=n else 0
def bases():
    for q in range(2,109):
        for d in range(1,7):
            if q**d>108:break
            M=[[sum((-1)**a*(q-1)**(j-a)*choose(i,a)*choose(d-i,j-a) for a in range(j+1))
                for j in range(d+1)] for i in range(d+1)]
            yield 'H(%d,%d)'%(d,q),M,M[0]
    for n in range(4,16):
        for d in range(2,n//2+1):
            if comb(n,d)>108:break
            M=[[sum((-1)**(j-a)*choose(d-a,j-a)*choose(d-i,a)*choose(n-d+a-i,a)
                    for a in range(j+1)) for j in range(d+1)] for i in range(d+1)]
            yield 'J(%d,%d)'%(n,d),M,[choose(n,i)-choose(n,i-1) for i in range(d+1)]
def schemes(cap):
    base=list(bases())
    def gen(label,A,f,start):
        for idx in range(start,len(base)):
            l,B,g=base[idx]
            if sum(f)*sum(g)>108 or len(f)*len(g)>cap:continue
            s=label+'*'+l if label else l
            M=[[x*y for x in r for y in t] for r in A for t in B]
            h=[x*y for x in f for y in g]
            yield s,M,h
            yield from gen(s,M,h,idx)
    yield from gen('',[[1]],[1],0)
def solve(A):
    # Solve coefficient matrix times a = -1. Return common denominator and numerators.
    n=len(A)
    if not n:return (1,[])
    M=[r+[-1] for r in A]
    d=1
    for i in range(n):
        k=next((k for k in range(i,n) if M[k][i]),None)
        if k is None:return None
        M[k],M[i]=M[i],M[k]
        h=M[i][i]
        for j in range(i+1,n):
            for l in range(i+1,n+1):
                M[j][l]=(h*M[j][l]-M[j][i]*M[i][l])//d
        d=h
    den=abs(d);v=[0]*n
    for i in reversed(range(n)):
        v[i],z=divmod(M[i][-1]*den-sum(M[i][l]*v[l] for l in range(i+1,n)),M[i][i])
        assert not z
    return den,v
def calc(scheme):
    name,M,f=scheme
    n=sum(f);r=len(f)
    assert sum(M[0])==n and all(row[0]==1 for row in M)
    assert all(sum(f[i]*M[i][j]*M[i][k] for i in range(r))==(n*M[0][j] if j==k else 0)
            for j in range(r) for k in range(j,r))
    count=0; cand=0; hits=[]; closest=None
    FULL=(1<<(r-1))-1
    @lru_cache(None)
    def vertices(mask):
        cols=[j for j in range(1,r) if mask>>(j-1)&1]
        C=[[row[j] for j in cols] for row in M]
        out=set()
        for ids in combinations(range(r),len(cols)):
            res=solve([C[i] for i in ids])
            if res is None:continue
            d,v=res
            L=[d+sum(x*y for x,y in zip(row,v)) for row in C]
            assert not any(L[i] for i in ids) and sum(a*b for a,b in zip(f,L))==d*n
            div=gcd(d,*v)
            out.add((d//div,tuple(x//div for x in v),tuple(x//div for x in L)))
        return sorted(out)
    S=10**13
    for mask in range(FULL+1):
        primal=[(Q(L[0],d),d,v) for d,v,L in vertices(FULL^mask) if min(L)>=0]
        theta,pd,pv=max(primal)
        assert theta>=1
        count+=1
        for d,v,L in vertices(mask):
            cand+=1
            a=[isqrt(abs(x)*S*S) for x in L]
            lo=sum(x*y for x,y in zip(a,f))
            if lo*lo*theta.denominator>=theta.numerator*d*n*S*S:continue
            if len({abs(x) for x in L if x})==1:
                rank=sum(y for x,y in zip(L,f) if x)
                if Q(sum(abs(x)*y for x,y in zip(L,f))*rank,d*n)>=theta:continue
            hi=lo+n
            assert hi*hi*theta.denominator<theta.numerator*d*n*S*S,(name,mask,v,theta,L)
            hits.append([name,n,mask,str(theta),pd,pv,d,v,L])
    return name,n,r,count,cand,hits
if __name__=='__main__':
    test=calc(('Qminus(5,3)',[[1,30,81],[1,2,-3],[1,-10,9]],[1,90,21]))
    assert any(x[2]==1 and x[3]=='28' and x[6]==2 and x[7]==(-1,) for x in test[-1])
    print('Known positive control',test,flush=True)
    cap=int(sys.argv[1]) if len(sys.argv)>1 else 8
    count=cand=total=0
    import multiprocessing as mp
    with mp.Pool(4) as pool:
        for name,n,r,c,v,hits in pool.imap(calc,schemes(cap)):
            count+=c;cand+=v;total+=1
            print(name,n,r,c,v,json.dumps(hits),flush=True)
    print('DONE',total,count,cand,flush=True)
