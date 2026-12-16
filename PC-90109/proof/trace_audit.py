"""Recover the individual spectrum branches via complementary permanents.

Requires Python >= 3.10 with assertions enabled. No input files or packages.
"""
from fractions import Fraction as F
from math import comb as C, factorial as fac
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def exact_divide(a,b):
    """Monic polynomials in ascending order over the integers."""
    assert b[-1]==1 and len(a)>=len(b)
    a=list(a)
    quotient=[0]*(len(a)-len(b)+1)
    for j in reversed(range(len(quotient))):
        v=a[j+len(b)-1]
        quotient[j]=v
        for h,y in enumerate(b):
            a[j+h]-=v*y
    assert not any(a)
    return quotient


@lru_cache(None)
def cyclotomic(q):
    poly=[-1]+[0]*(q-1)+[1]
    for d in range(1,q):
        if q%d==0:
            poly=exact_divide(poly,cyclotomic(d))
    return tuple(poly)


def scalar(a,phi):
    """Reduce modulo the cyclotomic polynomial and require a rational value."""
    a=list(a)
    for j in reversed(range(len(a)-len(phi)+1)):
        v=a[j+len(phi)-1]
        for h,y in enumerate(phi):
            a[j+h]-=v*y
    assert not any(a[1:])
    return a[0]


def probabilities(mask,q,pole):
    """Polynomial in t for a group of identical photons, with scaling suppressed.

    Each coefficient is stored in Z[z]/(z^q-1). Index s is the number
    of ring photons reaching the first output.
    """
    elem=[[1]+[0]*(q-1)]
    for j in range(q):
        if mask>>j&1:
            elem.append([0]*q)
            for h in reversed(range(1,len(elem))):
                prev=elem[h-1]
                for a,v in enumerate(prev):
                    elem[h][(a+j)%q]+=v
    out=[]
    for s,row in enumerate(reversed(elem)):
        norm=[0]*q
        for a,u in enumerate(row):
            if u:
                for b,v in enumerate(row):
                    norm[a-b]+=u*v
        f=fac(s+pole)*fac(len(elem)-1-s)
        out.append([f*x for x in norm])
    return out


def sector_traces(q):
    """For each polarization count j, sum squared output norms on all words."""
    n=q+1
    traces=[[[0]*q for _ in range(n)] for _ in range(n+1)]
    full=(1<<q)-1
    counts=[0]*(n+1)
    for mask in range(1<<q):
        # Use cyclic rotations only. Both colors' probabilities are invariant.
        orbit={(mask<<j & full)|(mask>>(q-j)) for j in range(q)}
        if min(orbit)!=mask:
            continue
        w=len(orbit)
        j=mask.bit_count()+1
        colors=[traces[j],traces[n-j]]
        counts[j]+=w
        counts[n-j]+=w
        x=probabilities(mask,q,1)
        y=probabilities(full^mask,q,0)
        for s,xs in enumerate(x):
            for h,yh in enumerate(y):
                arow,brow=(c[s+h] for c in colors)
                for a,u in enumerate(xs):
                    if u:
                        for b,v in enumerate(yh):
                            col=(a+b)%q
                            change=w*u*v
                            arow[col]+=change
                            brow[col]+=change
    assert counts==[C(n,j) for j in range(n+1)]
    phi=cyclotomic(q)
    ans=[[F(scalar(c,phi),fac(q)) for c in row] for row in traces]
    assert ans==ans[::-1]
    return ans


def expected(q,k,r):
    if r==0:
        return 1 if k==0 else q+1 if k==q else 0
    if k==0:
        return int(r==1)
    if r>min(k+1,q-k):
        return 0
    delta=(q+1)*k-(r-1)*(q-r+1)
    return F(q*C(q,r-1)*delta,k*(q-k)*C(q,k))


def multiplicity(n,d,r):
    def invariants(j):
        return C(j+d-1,j)*C(n-j+d-1,n-j) if j>=0 else 0
    return invariants(r)-invariants(r-1)


def check(q):
    n=q+1
    traces=sector_traces(q)
    previous=[0]*n
    top=F(1)
    nonconstant=0
    components=[]
    for r in range(n//2+1):
        delta=[a-b for a,b in zip(traces[r],previous)]
        previous=traces[r]
        components.append(delta)
        assert delta==[expected(q,k,r) for k in range(n)],(q,r,delta)
        for k,v in enumerate(delta):
            if not r or not k or not v:
                continue
            assert k<q and v>0
            nonconstant+=1
            peak_power=(v*(q-k)/q)**q*F(k,n*(q-k))**k
            top=max(top,peak_power)
    if q==5:
        assert top==3
    if q==15:
        assert top>2**q
    # Integer multiplicity and rank tests for fixed dimensions.
    for d in (1,2,3,4,n):
        mult=[multiplicity(n,d,r) for r in range(len(components))]
        assert all(x>=0 for x in mult)
        # For t>0 the symmetric branch is a single eigenvalue with two powers.
        rank=sum((1 if not r else sum(bool(x) for x in row))*mult[r]
                 for r,row in enumerate(components))
        assert rank==C(n+2*d-1,n)-n*C(n+d-1,n)   # all but the missing symmetric outputs
        rank_at_zero=sum(row[0]*m for m,row in zip(mult,components))
        assert rank_at_zero==d*C(q+d-1,q)
        assert 0<rank_at_zero<=rank<=d**n
    print("q",q,"polarization sectors",n+1,"nonconstant branches",nonconstant)
    return nonconstant


if __name__=="__main__":
    count=sum(check(q) for q in range(2,17))
    print("PASS complementary traces q=2 through 16,",count,"nonconstant branches")
