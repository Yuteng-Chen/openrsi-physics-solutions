"""Exact all-complex-activity test for the two-ended pencil. Run with python-flint."""
from functools import cache
from flint import fmpq_poly as P
import sys,time
z=P([0,1])
@cache
def W(n):
    return tuple(i for i in range(1<<n) if not i & (i>>1))
def T(n,x):
    # Z J Z^t R via subset transforms on a down-set
    d={i:c*z**i.bit_count() for i,c in zip(W(n),x,strict=True)}
    for j in range(n):
        b=1<<j
        for i in d:
            if i&b:d[i^b]+=d[i]
    for i in d:
        if i.bit_count()%2:d[i]=-d[i]
    for j in range(n):
        b=1<<j
        for i in d:
            if i&b:d[i]+=d[i^b]
    return d
def split(n,x):
    t=T(n,x)
    for bit in (0,1):
        yield [t[i>>2] if not i&1 and i>>(n+1)==bit else P() for i in W(n+2)]
def obs(n,x,steps):
    out=[]
    for j in range(steps):
        t=T(n,x)
        b=1<<(n-1)
        out.extend(t[i]+z*t.get(i+b,P()) for i in W(n-1))
        if j+1<steps:x=[t[(i>>2)+b] if not i&1 else P() for i in W(n)]
    return out
def trim(c,enlarge):
    g=P()
    for x in c:
        if x:g=g.gcd(x)
        if g==1:break
    if not g:return None
    if not enlarge:
        h=g
        for f in (z,z+1):
            while not h%f:h=h//f
        g=g/h
    return [x/g for x in c] if g!=1 else c
def reduce_cols(cols,enlarge):
    # polynomial weak Popov basis
    piv={}
    for c in cols:
        c=trim(c,enlarge)
        while c:
            d,j=max((x.degree(),i) for i,x in enumerate(c))
            if j not in piv:
                piv[j]=(d,c)
                break
            e,b=piv[j]
            if d<e:
                piv[j]=(d,c)
                d,c,e,b=e,b,d,c
            a=z**(d-e)*(c[j][d]/b[j][e])
            c=trim([x-a*y for x,y in zip(c,b,strict=True)],enlarge)
        if not c and not enlarge:return None
    return [c for d,c in piv.values()]
def determinant(A):
    d=P(1)
    for j in range(len(A)-1):
        u=A[j][j]
        if not u:return P()
        for i in range(j+1,len(A)):
            v=A[i][j]
            for k in range(j+1,len(A)):
                A[i][k]=(u*A[i][k]-v*A[j][k])/d
        d=u
    return A[-1][-1]
def select(cols,seed):
    import random
    I=list(range(len(cols[0])))
    random.Random(seed).shuffle(I)
    p=1009
    rows=[];top={}
    for i in I:
        r=[int(c[i](1).numerator)%p for c in cols]
        for j,t in top.items():
            h=r[j]
            r=[(x-h*y)%p for x,y in zip(r,t)]
        j=next((j for j,x in enumerate(r) if x),None)
        if j is None:continue
        s=pow(r[j],-1,p)
        top[j]=[s*x%p for x in r]
        rows.append([c[i] for c in cols])
        if len(rows)==len(cols):
            return [[r[j] for j in top] for r in rows]
    return []
def relation(cols,f):
    piv={}
    for j,c in enumerate(cols):
        a=[x%f for x in c]
        v=[P(int(i==j)) for i in range(len(cols))]
        for i,(b,w) in piv.items():
            q=a[i]
            if q:
                a=[(x-q*y)%f for x,y in zip(a,b)]
                v=[(x-q*y)%f for x,y in zip(v,w)]
        i=next((i for i,x in enumerate(a) if x),None)
        if i is None:
            if v[j]!=1:raise ValueError('normalization')
            return j,v
        g,u,_=a[i].xgcd(f)
        if g!=1:raise ValueError('modulus')
        piv[i]=([(x*u)%f for x in a],[(x*u)%f for x in v])
    return None
def prove(A,n):
    steps=1
    while steps<=4:
        cols=[obs(n,a,steps) for a in A]
        g=P()
        for seed in range(6):
            B=select(cols,seed)
            if not B:continue
            g=g.gcd(determinant(B))
            if g:
                for f in (z,z+1):
                    while not g%f:g=g//f
                if g==1:return A,steps
        if not g:steps+=1;continue
        for f,_ in g.factor()[1]:
            sol=relation(A,f)
            if sol:
                j,v=sol
                A[j]=[sum(q*x for q,x in zip(v,r))/f for r in zip(*A)]
                A=reduce_cols(A,True)
                break
        else:
            if all(relation(cols,f) is None for f,_ in g.factor()[1]):return A,steps
            steps+=1
    raise ValueError(n)
def main(limit):
    V=[[[P(1)]],[[P(1),P()]]]
    for n in range(2,limit+1):
        start=time.monotonic()
        raw=[c for v in V[n-2] for c in split(n-2,v)]
        A=reduce_cols(raw,True)
        if n>=4:A,steps=prove(A,n)
        V.append(A)
        if n<4:continue
        print('r',n+5,'m',n,'dim',len(A),'steps',steps,'PASS',round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
