"""Independent theta audit. NumPy proposes Gram factors, Python integers check them."""
from pathlib import Path
from itertools import product, combinations
from math import comb
import json, hashlib, sys, numpy as np
default_path = Path(__file__).resolve().parents[3] / "submission" / "round-2" / "PC-90066" / "dual.json"
source = Path(sys.argv[1]) if len(sys.argv)>1 else default_path
if not __debug__:
    raise RuntimeError("Checks require assertions")
data = source.read_bytes()
print("Input SHA-256",hashlib.sha256(data).hexdigest())
tests = json.loads(data)
def f(x):
    a,b,c,d,e,g=x
    return (a*b+c*d+e*e+g*g)%3
def add(x,y):
    return tuple((a+b)%3 for a,b in zip(x,y))
def neg(x):
    return tuple((-a)%3 for a in x)
def canon(x):
    return min(x,neg(x))
points = [x for x in product(range(3), repeat=6) if any(x) and x==canon(x) and not f(x)]
n=len(points)
assert n == 112
label={x:i for i,x in enumerate(points)}
adj = np.array([[int(i!=j and not f(add(x,y))) for j,y in enumerate(points)] for i,x in enumerate(points)])
assert (adj.sum(0)==30).all()
assert np.array_equal(adj @ adj,20*np.eye(112)-8*adj+10)
# Construct graph automorphisms and then check them by adjacency equality.
def reflection(z):
    def transform(v):
        b=(f(add(v,z))-f(z))%3
        return canon(add(v,tuple((-b*f(z)*a)%3 for a in z)))
    p = [label[transform(v)] for v in points]
    assert sorted(p)==list(range(112)) and np.array_equal(adj[np.ix_(p,p)],adj)
    return p
perms=[reflection(x) for x in product(range(3),repeat=6) if x==canon(x) and f(x)]
def orbit(seed,generators):
    reached = set(seed)
    stack = list(seed)
    while stack:
        s=stack.pop()
        for g in generators:
            y=tuple(sorted(g[a] for a in s))
            if y not in reached:
                stack.append(y)
                reached.add(y)
    return reached
assert len(orbit([(0,)],perms))==112
roots=[tuple(d[1:]) for d,w in tests]
assert all(len(d)==4 and d[0]==0 and sorted(set(d))==d and d[-1]<112 for d,w in tests)
triples=orbit(roots,[p for p in perms if p[0]==0])
assert len(triples)==comb(111,3)
print(f"Automorphisms explicitly checked: {len(perms)}. Rooted triples covered: {len(triples)}.")
# M = 270450 I + Y - 10000 J, in integer units. We check D = h² M − B Bᵀ
# has strictly positive diagonal dominance by row, using exact Python integers.
h=2**20
smallest=h*h
for d,w in tests:
    keep=[a for a in range(112) if a not in d]
    edges=[(i,j) for i,j in combinations(range(108),2) if adj[keep[i],keep[j]]]
    assert len(w)==len(edges) and all(type(t)==int for t in w)
    M=np.eye(108,dtype=int)*270450-10000
    for (i,j),weight in zip(edges,w):
        M[i,j]+=weight
        M[j,i]+=weight
    # Floating point only proposes the factor.
    B=np.rint(h*np.linalg.cholesky(M-np.eye(108))).astype(int).tolist()
    assert all(type(t)==int for row in B for t in row)
    D=[[h*h*m-sum(x*y for x,y in zip(b,c)) for m,c in zip(row,B)] for row,b in zip(M.tolist(),B)]
    slack=min(2*row[i]-sum(map(abs,row)) for i,row in enumerate(D))
    assert slack>0
    smallest=min(slack,smallest)
print(f"Exact positive Gram residuals on {len(tests)} matrices. Minimum row slack {smallest}/{h*h}.")
print("PASS, all theta dual matrices positive definite.")
