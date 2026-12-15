"""Independent group and ordered high-rank spectrum checks. Supply package path."""
from pathlib import Path
from collections import Counter
from itertools import product
import sys, numpy as np
import json, gzip, math
base=Path(sys.argv[1])
high=base/'high'
import hashlib
# SHA-256 of 2 bytes per count at orders 2..108, compared against OEIS A000001.
count_digest='5cc5e181445b1e9c6314301480dab53db1c0ee70c487a6f7b87db4f4ca252c69'
families=json.loads((high/'families.json').read_text())
mapping={k:t for t,g in families.items() for k in g}
assert len(mapping)==sum(map(len,families.values()))
tables={}
for line in (high/'high.txt').read_text().splitlines()[1:]:
    key,n,r,*z=line.split()
    n,r=int(n),int(r)
    assert key not in tables
    f=np.array(z[:r],dtype=np.int64)
    A=np.array(z[r:],dtype=np.int64).reshape(r,r)
    assert sum(f)==n and f[0]==1 and min(f)>0
    tables[key]=(f,A)
assert set(tables)==set(families)
ranks=Counter();orders=Counter();hits=set();ids=set()
def group(n,name,M):
    orders[n]+=1
    # Construct rational orbits through the generators of each cyclic subgroup.
    I=np.arange(n)
    inv=np.argmin(M,axis=1)
    assert (M[inv,I]==0).all()
    part=np.full(n,-1)
    r=0
    for a in range(n):
        if part[a]>=0: continue
        cyclic=[0];b=a
        while b:
            cyclic.append(b)
            b=M[b,a]
        gens=[v for i,v in enumerate(cyclic) if math.gcd(i,len(cyclic))==1]
        z=np.unique(M[M[:,gens],inv[:,None]])
        assert np.all(part[z]<0)
        part[z]=r
        r+=1
    ranks[n,r]+=1
    if r<=18:assert name not in mapping;return
    key=mapping[name];hits.add(name)
    f,A=tables[key]
    assert len(f)==r and sum(f)==n
    sizes=np.bincount(part)
    assert np.array_equal(sizes,A[0]) and np.all(A[:,0]==1)
    assert np.array_equal(A.T@(f[:,None]*A),n*np.diag(sizes))
    assert np.all(abs(A)<=sizes)
    # For every ordered product of rational classes, count all products at
    # each group element. Then check each simultaneous character exactly.
    at=np.bincount(((part[:,None]*r+part)*n+M).ravel(),minlength=r*r*n).reshape(r*r,n)
    reps=np.unique(part,return_index=True)[1]
    assert np.array_equal(at[:,reps][:,part],at)
    assert np.array_equal((at[:,reps]@A.T).T.reshape(r,r,r),A[:,:,None]*A[:,None,:])

def factors(n,lo=2):
    yield (n,)
    for d in range(lo,math.isqrt(n)+1):
        if n%d==0:
            for t in factors(n//d,d):
                if t[0]%d==0:yield (d,)+t
for n in range(2,109):
    for g in factors(n):
        X=np.array(list(product(*(range(i) for i in g))))
        M=np.ravel_multi_index(((X[:,None,:]+X[None,:,:])%g).transpose(2,0,1),g)
        group(n,'Ab_'+'x'.join(map(str,g)),M)
print('Abelian invariant factor groups',sum(orders.values()),flush=True)
with gzip.open(base/'normal'/'groups.txt.gz','rt') as src:
    for line in src:
        n,j,values=line.split(' ',2);n,j=int(n),int(j)
        assert 1<=j and (n,j) not in ids
        ids.add((n,j))
        M=np.fromstring(values.strip()[1:-1],sep=',',dtype=int).reshape(n,n)-1
        I=np.arange(n)
        assert np.all(M[0]==I) and np.all(M[:,0]==I) and not np.array_equal(M,M.T)
        assert np.all(np.sort(M,axis=1)==I) and np.all(np.sort(M.T,axis=1)==I)
        # All triples rather than a generator reduction.
        assert np.array_equal(M[M[:,:,None],I],M[I[:,None,None],M])
        group(n,f'Full_{n}-{j}',M)
assert hashlib.sha256(b''.join(orders[n].to_bytes(2,'big') for n in range(2,109))).hexdigest()==count_digest
assert all(j<=orders[n] for n,j in ids) and hits==set(mapping)
print('All orders match A000001;',len(ids),'nonabelian tables,',sum(orders.values()),'total')
assert max(r for n,r in ranks if n<=63)<=32
for a,b in [(2,18),(19,32),(33,64)]:
    print('ranks',a,b,'groups',sum(k for (n,r),k in ranks.items() if a<=r<=b))
for exhaustive in (True,False):
    chosen=[(sum(f),len(f)) for f,A in tables.values() if (len(f)<=32)==exhaustive]
    print('exhaustive' if exhaustive else 'sampled',len(chosen),'tables',sum(1<<(r-1 if exhaustive else 22) for n,r in chosen),'trials')
    if not exhaustive:print('sampled orders',sorted(map(int,set(n for n,r in chosen))))
print('PASS all 301 high-rank labels and all integer character identities')
