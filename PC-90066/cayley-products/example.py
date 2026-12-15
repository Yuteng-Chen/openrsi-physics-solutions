"""Independent active-system test for affine C6 and C4, and their product."""
from itertools import combinations
from fractions import Fraction as Q
from math import isqrt

def solve(rows):
    a = [[Q(x) for x in row]+[Q(-1)] for row in rows]
    for j in range(len(a)):
        k = next((i for i in range(j,len(a)) if a[i][j]),None)
        if k is None:
            return None
        a[j],a[k] = a[k],a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for i in range(len(a)):
            if i != j:
                a[i] = [x-a[i][j]*y for x,y in zip(a[i],a[j])]
    return tuple(row[-1] for row in a)

def bounds(rows,coeff):
    scale = 10**24
    lo = hi = 0
    for row,mult in rows:
        v = abs(1+sum(x*b for x,b in zip(row,coeff)))
        num = v.numerator*scale**2
        den = v.denominator
        r = isqrt(num//den)
        lo += mult*r
        hi += mult*(r+int(r*r*den != num))
    n = sum(m for _,m in rows)
    return Q(lo*lo,n*scale**2),Q(hi*hi,n*scale**2)

def test(rows):
    vs = {solve(s) for s in combinations([r for r,m in rows],len(rows[0][0]))}
    vs.discard(None)
    costs = {x:bounds(rows,x) for x in vs}
    lo,hi = map(min,zip(*costs.values()))
    print(len(vs),'distinct vertices, minimum cost enclosed by',lo,hi)
    assert hi-lo < Q(1,10**20)
    return lo,hi,costs

a = [(2,1),(1,2),(-1,2),(-2,1)]
b = [(2,1),(0,2),(-2,1)]
l1,h1,_ = test([((s,),m) for s,m in a])
l2,h2,_ = test([((t,),m) for t,m in b])
l,h,vs = test([((s,t,s*t),m*n) for s,m in a for t,n in b])
nonpure = [lo for (x,y,z),(lo,hi) in vs.items() if x*y != z]
assert nonpure and l <= h1*h2 and l1*l2 <= h
assert 6 < l and h < 24
print(len(nonpure),'non-product vertices, all costs >=',float(min(nonpure)))
print('PASS: independent product interval overlaps the product of factor intervals.')
