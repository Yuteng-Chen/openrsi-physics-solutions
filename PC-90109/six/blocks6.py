"""Independent integer computation on the balanced six-qubit block."""
from verify6 import numbers
from itertools import permutations
from math import prod
import numpy as np
if not __debug__:raise RuntimeError("enable assertions")
qs,g=numbers(list(range(6)))
words=sorted(set(permutations((0,0,0,1,1,1))))
ids={x:j for j,x in enumerate(words)}
a=np.zeros((20,20,6,5),dtype=np.int64)
for i,x in enumerate(words):
    for p,v in zip(qs,g):
        a[ids[tuple(x[k] for k in p)],i]+=v
# Do all subsequent operations over Python integers modulo Phi_5.
A=a.transpose(2,3,0,1).astype(object)
def reduced(z):return z-z[4:5]
def mul(x,y):
    return reduced(np.stack([sum(x[j]@y[(i-j)%5] for j in range(5)) for i in range(5)]))
def trace(x):
    z=np.trace(reduced(x),axis1=1,axis2=2)
    assert not z[1:].any()
    return z[0]
A=[reduced(x) for x in A]
eigs=[[120,120],[180,300],[120,400,600],[180,700],[720],[720]]
for k,x in enumerate(A):
    assert not reduced(x-x[[0,4,3,2,1]].transpose(0,2,1)).any()
    for j in range(k):
        h=mul(x,A[j])
        if (j,k)==(0,5):assert not (h-120*x).any()
        else:assert not h.any()
    p=x.copy()
    for i in range(1,len(set(eigs[k]))+1):
        assert trace(p)==sum(v**i for v in eigs[k])
        p=mul(p,x)
    p=x.copy()
    for v in sorted(set(eigs[k])):p=mul(p,x)-v*p
    assert not p.any()
    print('coefficient',k,'nonzero eigenvalues',eigs[k])
print('PASS balanced spectrum including shared symmetric line')
