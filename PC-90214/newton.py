"""Independent finite-vector check. Python 3.12 + python-flint 0.9.0. Run with argument 18."""
from flint import fmpz_poly as P, fmpz_mat, fmpz
from functools import cache
from itertools import chain
import time,sys
x=P([0,1]);zero=P()
@cache
def paths(n):
    if n==0:return ['']
    if n==1:return ['0','1']
    return [p+'0' for p in paths(n-1)]+[p+'01' for p in paths(n-2)]

def compat(n,a):
    # direct recurrence on the final input and output bits
    if n==0:return a
    k=len(paths(n-1))
    b=a[:k]; c=a[k:]
    if n==1:return [b[0]+x*c[0],b[0]]
    return compat(n-1,[u+x*v for u,v in zip(b,c)]+b[len(c):])+compat(n-2, [u+x*v for u,v in zip(b[:len(c)],b[len(c):])]+b[k-len(c):len(c)])
@cache
def idx(n):
    lookup={p:k for k,p in enumerate(paths(n))}
    return [-1 if p[0]=='1' else lookup[p[2:]] for p in paths(n+2)]
def S(n,a):
    b=compat(n,a)+[zero]
    return [b[i] for i in idx(n)]
def expand(n,a):
    b=S(n,a);k=len(paths(n+1))
    return (b[:k]+[zero]*(len(b)-k),[zero]*k+b[k:])
def F(n,a):
    k=len(paths(n-2)); h=len(paths(n-3)); t=len(paths(n-1))
    # order ...00,...10,...01
    part1=[(1+x)*(a[j]+x*(a[k+j] if j<h else zero))+x*a[t+j] for j in range(k)]
    part2=[a[j]+(x*a[j+h] if j+h<k else zero)+(1+x)*a[k+j] for j in range(h)]
    return part1+part2
def tests(n,a):
    return F(n,a)+F(n,S(n-2,a[len(paths(n-1)):]))
def prim(a):
    g=zero
    for c in a:
        if c:
            g=g.gcd(c)
            if g==1:return a
    if not g:return []
    return [v//g for v in a]
def compress(cols):
    B={}
    for a in cols:
        a=prim(a)
        while a:
            i=next(i for i,c in enumerate(a) if c[0])
            d=max(c.degree() for c in a)
            if i not in B:
                B[i]=a,d
                break
            b,e=B[i]
            if d<e:
                B[i]=a,d
                a,b=b,a
            u,v=b[i][0],a[i][0]
            a=prim([u*s-v*t for s,t in zip(a,b,strict=True)])
    return [a for a,_ in B.values()]
from random import Random
def minor(C,seed):
    p=65537;r=Random(seed);val=r.randrange(1,p)
    rows=list(range(len(C[0])));r.shuffle(rows)
    piv={}; chosen=[]
    for j in rows:
        a=[int(b[j](val))%p for b in C]
        for i,b in piv.items():
            a=[(u-v*a[i])%p for u,v in zip(a,b)]
        i=next((i for i,c in enumerate(a) if c),None)
        if i is None:continue
        piv[i]=[(s*pow(a[i],-1,p))%p for s in a]
        chosen.append(j)
        if len(chosen)==len(C):break
    if len(chosen)!=len(C):return zero
    M=[[C[i][j] for i in piv] for j in chosen]

    degree=sum(max(a.degree() for a in col) for col in zip(*M))
    values=[fmpz_mat([[a(j) for a in row] for row in M]).det() for j in range(degree+1)]
    det=zero; basis=P(1); fac=fmpz(1)
    for j in range(degree+1):
        coefficient,r=divmod(values[0],fac)
        if r: raise ValueError('interpolation')
        if coefficient:det+=basis*coefficient
        basis*=x-j;fac*=j+1
        values=[t-s for s,t in zip(values,values[1:])]
    return det
def resid(C):
    g=zero
    for i in range(3):
        g=g.gcd(minor(C,i))
        if g:
            g=g//g.content()
            for f in [x,x+1]:
                while g%f==0:g=g//f
            if g.degree()==0:break
    return g
from flint import fmpq_poly as Q, fmpq_mat
def rank(C,f):
    # Scalar expansion of K=Q[x]/f in its power basis.
    r=f.degree()
    h=Q(f)
    dim=len(C)*r
    n=len(C[0])*r
    entries=[]
    for c in C:
        a=[Q(v)%h for v in c]
        for j in range(r):
            entries.extend(t[k] for t in a for k in range(r))
            if j+1<r:a=[(t*Q(x))%h for t in a]
    d=fmpq_mat(dim,n,entries).rank()
    if d%r: raise ValueError('scalar multiple')
    return d//r
def validate(n):
    A=[[[P(1)]],[[P(1),P()]]]
    for k in range(2,n+1):
        start=time.monotonic()
        B=compress(chain.from_iterable(expand(k-2,a) for a in A[k-2]))
        A.append(B)
        if k>=4:
            C=[tests(k,a) for a in B]
            g=resid(C)
            if not g:raise ValueError('no nonzero minor')
            for f,_ in g.factor()[1]:
                u=rank(B,f);v=rank(C,f)
                print('factor',f,'ranks',u,v,flush=True)
                if u!=v:raise ValueError('rank failed')
            print('m',k,'dim',len(B),'PASS',round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':validate(int(sys.argv[1]))
