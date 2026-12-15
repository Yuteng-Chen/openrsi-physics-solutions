"""Rebuild every recorded abelian orbital table by complex character sums."""
import numpy as np
from math import gcd,prod
from itertools import product
from collections import Counter
import json
from pathlib import Path
from build import groups
def check():
    records=json.load(open('tables.json'))
    names=set();full=set();seen=set();cache={}
    lines=Path('schemes.txt').read_text().splitlines()
    assert lines[0]=='Control 112 3 1 90 21 1 30 81 1 2 -3 1 -10 9'
    assert len(lines)==1+len(records)
    for line,(name,A,f,part,gens) in zip(lines[1:],records):
        assert name not in names
        names.add(name)
        g=tuple(map(int,name.split('_')[1].split('x')))
        seen.add(g)
        n=prod(g);r=len(f)
        assert 2<=n<=108 and 2<=r<=18
        assert line==' '.join(map(str,[name,n,r,*f,*sum(A,[])]))
        if g not in cache:
            X=list(product(*(range(m) for m in g)))
            ix={x:j for j,x in enumerate(X)}
            units=[u for u in range(g[-1]) if gcd(u,g[-1])==1]
            orbits=[min(ix[tuple(u*a%b for a,b in zip(x,g))] for u in units) for x in X]
            _,labs=np.unique(orbits,return_inverse=True)
            W=np.exp(2j*np.pi*((np.array(X)/np.array(g))@np.array(X).T))
            cache[g]=X,ix,labs.ravel(),W
        X,ix,labs,W=cache[g]
        assert len(part)==max(labs)+1
        if not gens:
            full.add(g);assert part==list(range(r)) and name.startswith('Full_')
        bins=np.array(part)[labs];assert bins[0]==0 and (bins==0).sum()==1
        parent=list(range(len(part)))
        def root(i):
            while parent[i]!=i:i=parent[i]
            return i
        for M in gens:
            assert all(g[i]*M[i][j]%g[j]==0 for i in range(len(g)) for j in range(len(g)))
            p=[ix[tuple(y)] for y in (np.array(X)@M%g)]
            assert sorted(p)==list(range(n))
            for i,j in enumerate(p):parent[root(labs[i])]=root(labs[j])
        ids=[root(i) for i in range(len(part))]
        assert len(set(ids))==r==len(set(zip(ids,part)))
        Y=W@np.eye(r)[bins]
        assert np.max(abs(Y-Y.real.round()))<1e-8
        assert Counter(map(tuple,Y.real.round().astype(int)))==Counter(dict(zip(map(tuple,A),f)))
        assert sum(f)==n and (Y[0].real.round()==A[0]).all()
    assert seen==set(groups()) and full=={g for g in seen if max(cache[g][2])+1<=18}
    print('PASS',len(seen),'groups',len(full),'full power partitions',len(records)-len(full),'extra automorphism partitions')
if __name__=='__main__':check()
