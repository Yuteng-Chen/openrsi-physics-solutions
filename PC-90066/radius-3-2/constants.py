"""Exact scalar tests, with all finite decimals read as rationals."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Enable assertions")
eps = Q(108,2**21)
assert Q(108,1024)-eps*(2+eps)>Q('.324')**2
ell = Q(260,9)
t = Q('.55')
assert 30*100*108 < t**2*(ell**2+8*ell-20)**2
assert 4*6*Q('.205')**2>1
assert 4*Q(121,9)*Q('.137')**2>1
v = Q('2.449')
assert v*v<6 and 4*v*(2+v)*Q('.023')>1
assert Q('.023')**2*Q(27,4)<Q('.060')**2
assert Q('1.58')**2<Q('2.5') and 4*(2+Q('1.58'))**2*Q('.020')>1
# Cauchy applied to (.55,sqrt(1-.55^2)) and (t,sqrt(1-t^2)).
u = Q('1.198')
assert u**2*(1-t*t)>1 and Q('.342')>Q('.060')*u*t
assert Q('.342')*t+Q('.060')*u*(1-t*t)<Q('.239')
d = Q(3,2)
assert Q('.324')-d/8>Q('.136')
assert 4*Q('.205')**2*d<1
assert (Q('.205')*Q('.136')+Q('.269'))**2*d<Q('.136')
print('PASS: compression, Perron shift, derivatives, remainder, tail and strict gain through 3/2.')
