"""Finite abelian groups in invariant-factor form, with power and extra automorphisms."""
from math import gcd,lcm,prod
from itertools import product
from collections import Counter
import numpy as np
def groups(start=1,room=108):
    for n in range(max(start,2),room+1,start):
        yield (n,)
        for h in groups(n,room//n):yield (n,)+h
def units(n):return [x for x in range(1,n+1) if gcd(x,n)==1]
def power_data(g):
    X=np.array(list(product(*(range(m) for m in g))),dtype=np.int64)
    n=g[-1];u=np.array(units(n),dtype=np.int64)
    base=np.array([prod(g[i+1:]) for i in range(len(g))])
    images=(X[:,None,:]*u[None,:,None]%g)@base
    first,labels=np.unique(images.min(1),return_inverse=True)
    labels=labels.ravel()
    # Character sums over generators of each cyclic subgroup by Mobius inversion.
    reps=X[first]
    dot=(X*(n//np.array(g)))@reps.T%n
    orders=n//np.gcd.reduce(np.c_[np.full(len(reps),n),reps*(n//np.array(g))],axis=1)
    C=np.zeros_like(dot)
    for j,h in enumerate(orders):
        for d in range(1,h+1):
            if h%d==0:C[:,j]+=mu(h//d)*d*((dot[:,j]*(h//d))%n==0)
    assert np.array_equal(C[0],np.bincount(labels))
    return X,base,first,labels,C
def mu(t):
    s=1
    for p in range(2,t+1):
        if t%p==0:
            s=-s;t//=p
            if t%p==0:return 0
    return s
def table(C,part):
    L=np.zeros((C.shape[1],max(part)+1),dtype=np.int64)
    L[np.arange(len(part)),part]=1
    W=C@L
    a,idx,cnt=np.unique(W,axis=0,return_index=True,return_counts=True)
    order=np.argsort(idx)
    A=a[order];f=cnt[order]
    assert len(f)==L.shape[1] and np.array_equal((A.T*f)@A,np.diag(len(C)*A[0]))
    return A.tolist(),f.tolist()
def label(g):return 'x'.join(map(str,g))
if __name__=='__main__':
    counts=Counter()
    for g in groups():
        X,base,first,ids,C=power_data(g)
        r=len(first);counts[r]+=1
        if r>16:print(label(g),r)
        table(C,list(range(r)))
    print(sum(counts.values()),sorted(counts.items()))
