"""Entrywise perturbation radii in the physical normalization. Standard library."""
from fractions import Fraction as F
from itertools import permutations
from math import prod, factorial
if not __debug__: raise RuntimeError("enable assertions")
for n,t,radius,entries,ratio in [
    (5,F(2,3),F(1,8000),(334,236,417,301,84),F(24,23)),
    (6,F(1,2),F(1,500000),(500,224,300,250,133),F(20,19))]:
    q=n-1
    h,s,k,u,v=[F(x,1000) for x in entries]
    assert h>=1-t and s*s>=(1-t)*t/q and k>=(1+t)/q
    if n==5:
        assert (q*u)**2>=1+t*t and q*v>=1-t
        assert ratio==112*t*t/(24+120*t**4)
    else:
        # 2.236 < sqrt(5) < 2.237
        assert 2236**2<5000000<2237**2
        assert (q*u)**2>=1+F(2237,4000) and (q*v)**2>=1-F(2236,4000)
        assert ratio==2*q*t/((q-1)*(1+n*t**q))
    def cap(i,j):
        if i==0 or j==0:return h if i==j else s
        a=abs(i-j)
        return (k,u,v)[min(a,q-a)]
    err=F(0)
    for p in permutations(range(n)):
        if p==tuple(range(n)):continue
        b=[cap(i,j) for i,j in enumerate(p)]
        err+=2*(prod(x+radius for x in b)-prod(b))
    det2=(1-t)/q**q
    gap=(3 if n==5 else 2)*t**q*det2
    gain=factorial(q)*(1+n*t**q)*det2*(ratio-1)
    assert 0<err<gap<gain
    print('PASS n',n,'radius',radius,'error <=',err,'gap',gap,'gain',gain)
