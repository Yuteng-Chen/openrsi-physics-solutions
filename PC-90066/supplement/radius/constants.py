"""Rational arithmetic for the explicit Frobenius radius, no floating point."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Assertions required")
eps=Q(108,2**21)
a=Q(8,25)
assert Q(108,1024)-eps*(2+eps)>a*a
r=Q(3,4)
m=Q(17,5)
c=Q(205,1000)
assert 4*6*c*c>1
assert 4*Q(121,9)*Q(137,1000)**2>1
u=Q(1843,1000);v=Q(2449,1000)
assert u*u<m and v*v<6
assert Q(1,2)/(u*v*(u+v))<Q(26,1000)
assert Q(342,1000)**2+Q(27,4)*Q(26,1000)**2<Q(35,100)**2
assert 64*(m-r)**3*Q(3,100)**2>1
assert r/(m-r)<1
k=Q(163,1000)
assert a-r*(1+a*a)/(2*(m-r))>k
assert (1-Q(82,100))**2>c**2*r
assert Q(82,100)**2*k>r*(Q(35,100)+Q(3,100)*r)**2
print("PASS: compression >= 0.32, tail >= 0.163 * distance, strict exclusion through 3/4.")
