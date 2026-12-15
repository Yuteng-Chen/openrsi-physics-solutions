#!/usr/bin/env python3
"""Integer check of the local mass-12 obstruction. Python 3.9+."""
from itertools import combinations, product
from math import comb as C

def require(ok, why):
    if not ok:
        raise ValueError(why)

def features(n,h,e,w):
    return (1,h,C(h,2),C(h,3),n,n*h,n*C(h,2),C(n,2),C(n,2)*h,C(n,3),
            e,e*n,e*h,w,int(n==0))

# The final coefficient is an indicator of n=0, bounded in expectation only
# in the case of five ternary sites.
WITNESS = {
    3: (0,1,-1,1,-1,0,0,1,0,0,2,-1,0,1,0),
    4: (0,12,-12,5,-5,-4,4,6,0,-3,0,0,0,0,0),
    5: (-10,0,6,0,6,0,-2,-3,0,1,1,0,0,-1,10)
}

def dot(x,y):
    require(len(x)==len(y), "feature dimension")
    return sum(a*b for a,b in zip(x,y))

def moment_upper(r):
    q=7-r
    counts=[128*C(r,i)*C(q,j)*3**i//(4**i * 2**j)
            for i in range(4) for j in range(4-i)]
    return (*counts,48*C(r,2),12*C(r,2)*(8+3*(r-2)),24*C(r,2)*q,24*r*C(r-1,2),1)

def audit():
    p=[x-2*C(x,2)+3*C(x,3) for x in range(6)]
    require(min(p)>=0 and p[5]==15, "binary majorant")
    require(128*sum(C(5,x)*p[x] for x in range(6))*3==32*15*32, "binary mass")
    for r,coeff in WITNESS.items():
        q=7-r
        require(coeff[-1]==0 or (r==5 and coeff[-1]>0), "indicator sign")
        tests = 0
        for n in range(r+1):
            pairs=list(combinations(range(n),2))
            # Exhaust all labelled simple graphs, including ones that the
            # original ternary code may never realize.
            for bits in product((0,1), repeat=len(pairs)):
                e=sum(bits)
                deg=[sum(b for b,ij in zip(bits,pairs) if i in ij) for i in range(n)]
                if 2*n-e>6 or any(d>2 for d in deg):
                    continue
                w=sum(C(d,2) for d in deg)
                for h in range(q+1):
                    if not all(h+d in (2,3) for d in deg):
                        continue
                    require(dot(coeff,features(n,h,e,w))>=0,(r,n,h,bits))
                    tests+=1
        inside=12*dot(coeff,features(r,q,C(r,2),r*C(r-1,2)))
        upper=dot(coeff,moment_upper(r))
        require(inside>upper,(r,inside,upper))
        print(f"r={r}: {tests} exterior graphs/hit counts, U contribution {inside} > full upper {upper}")

if __name__=="__main__":
    audit()
