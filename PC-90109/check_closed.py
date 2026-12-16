"""Exact regression of the finite identities in closed.md using only integers and fractions."""
from fractions import Fraction as F
from math import comb as C

if not __debug__:
    raise RuntimeError("Enable assertions")

def dim(n,r):
    return C(n,r) - (C(n,r-1) if r else 0)

def rise(x,i):
    v=1
    for j in range(i):
        v*=x+j
    return v

def branch(q,k,r):
    return F(q*C(q,r-1)*((q+1)*k-(r-1)*(q-r+1)),k*(q-k)*C(q,k))

def regression(q,k):
    n=q+1
    h=min(k,q-k)
    ring=[0]
    dist=[F((-1)**l*q*C(q-l,l)*C(q-2*l,k-l),q-l) for l in range(h+1)]
    assert sum(dist)==0
    moments=[sum(x*C(k-l,j) for l,x in enumerate(dist)) for j in range(k+1)]
    for j in range(1,k+1):
        assert moments[j]==F(q*C(k-1,j-1)*C(q-k+j-1,j),q-k)
    for r in range(1,h+1):
        b=moments[r]
        total=sum(F((-1)**(r-j)*C(k-j,r-j)**2,C(q-r-j+1,r-j))*moments[j]
                  for j in range(1,r+1))
        m=r-1
        assert total==b*F(rise(q-r-k+1,m)*rise(q-r+2,m),rise(q-2*r+2,m)*rise(q-k+1,m))
        w=total/C(q-2*r,k-r)
        assert w==F(dim(q,r)*q*C(q-1,r-1),(q-k)*C(q-1,k-1))
        ring.append(w)
    assert sum(ring)==C(q,k)
    # Direct inversion of inclusion moments on all n sites, independent of the pole split.
    full=[]
    coeff=[]
    for r in range(1+min(k+1,q-k)):
        m=k+1
        b=sum(x*C(m-l,r) for l,x in enumerate(dist))
        b-=sum(v*C(m-j,r-j)*C(n-r-j,m-r) for j,v in enumerate(full))
        w=b/C(n-2*r,m-r)
        full.append(w)
        if r==0:
            assert w==0
            continue
        pole=ring[r-1]*F(q-k-r+1,q+3-2*r)
        if r<=h:
            pole+=ring[r]*F(k-r+1,q+1-2*r)
        assert w==pole
        a=branch(q,k,r)
        assert w*n==dim(n,r)*a
        assert a>0 and (not coeff or coeff[-1]<a)
        coeff.append(a)
    assert sum(full)==C(q,k)
    if 2*k<q:
        assert coeff[-1]==F(q*(k+1),q-k)
    else:
        assert coeff[-1]==q*(1+F(2*k+1-q,k*(k+1)))<=q+1
    return len(coeff)

if __name__=='__main__':
    cases=branches=0
    for q in [*range(2,41),50,60,80,100]:
        for k in range(1,q):
            branches+=regression(q,k)
            cases+=1
    print("PASS",cases,"(q,k) pairs and",branches,"branches")
