"""Second exact check of the PPT certificates using all 120 regular words.
Only the witness columns and interval endpoints are imported, not the maps
from Bell pairs to permutations, polynomial arithmetic or PSD checker."""
from itertools import permutations,product
from dataclasses import dataclass
from flint import fmpz_mat
from allcuts5 import DATA, DEN, GAP, ENDS
if not __debug__: raise RuntimeError("enable assertions")
@dataclass(frozen=True)
class Gaussian:
    real:int=0
    imag:int=0
    def __add__(self,b):
        if isinstance(b,int): b=Gaussian(b)
        return Gaussian(self.real+b.real,self.imag+b.imag)
    __radd__=__add__
    def __neg__(self):return Gaussian(-self.real,-self.imag)
    def __sub__(self,b):return self+(-b)
    def __mul__(self,b):
        if isinstance(b,int): b=Gaussian(b)
        return Gaussian(self.real*b.real-self.imag*b.imag,self.real*b.imag+self.imag*b.real)
    __rmul__=__mul__
    def conjugate(self):return Gaussian(self.real,-self.imag)
sites=tuple(range(5))
words=list(permutations(sites))
def witness(A):
    # Form the index equalities for T_j T_k^*, then exchange input and
    # output at each transposed site. Input nodes are numbered 5 through 9.
    B=tuple(i for i in sites if i not in A)
    if len(A)==1:
        types=[[([(A[0],p[0])],p[1:]) for p in list(permutations(B))[::2]]]
    else:
        types=[[([(a,b)],tuple(i for i in A+B if i not in (a,b))) for a,b in product(A,B)],
               [([(A[0],p[0]),(A[1],p[1])],p[2:]) for p in permutations(B)]]
    R={q:Gaussian() for q in words}
    assert len(types)==len(DATA[A])
    for ops,cols in zip(types,DATA[A]):
        for col in cols:
            v=[Gaussian(*z) for z in col]
            v.append(-sum(v))
            assert len(v)==len(ops)
            for j,(edges,free) in enumerate(ops):
                for k,(back,other) in enumerate(ops):
                    links=edges+[(a+5,b+5) for a,b in back]+[(a,b+5) for a,b in zip(free,other)]
                    def tr(i): return (i+5)%10 if i%5 in A else i
                    pairs=[sorted((tr(u),tr(vv))) for u,vv in links]
                    assert all(i<5<=h for i,h in pairs)
                    q=tuple(h-5 for i,h in sorted(pairs))
                    R[q]+=v[j]*v[k].conjugate()
    return R
def mult(p,q):
    out=[Gaussian()]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):out[i+j]+=a*b
    return out
def homogeneous(q,a,b,c,d):
    p=[Gaussian(1)]
    for i in range(1,5):
        j=q[i]
        z=(Gaussian(1),Gaussian(0,1),Gaussian(-1),Gaussian(0,-1))[(j-i)%4] if j else 0
        p=mult(p,[a+z*b,c+z*d])
    return p
# Split the regular module by commuting swaps of labels 0/1 and 2/3.
def axis(w):
    u=w.index(0)>w.index(1)
    v=w.index(2)>w.index(3)
    return tuple(i^1 if (i<2 and u) or (2<=i<4 and v) else i for i in w),u,v
reps=[w for w in words if axis(w)[0]==w]
assert len(reps)==30 and GAP==3 and DEN==64
entries=[]
for x in reps:
    row=[]
    for y in words:
        r,u,v=axis(y)
        row.append((tuple(x.index(i) for i in y),reps.index(r),u,v))
    entries.append(row)
count=0
for idx,((a,b),(c,d)) in enumerate(zip(ENDS,ENDS[1:])):
    assert max(a,b,c,d)<=5
    polys={q:homogeneous(q,a,b,c,d) for q in words}
    cuts=[None] if idx in (0,4) else list(DATA)
    for A in cuts:
        R=witness(A) if A else dict.fromkeys(words,Gaussian())
        for k in range(5):
            p=sum(v[k] for v in polys.values())
            t=homogeneous((0,1,2,3,4),a,0,c,0)[k]
            assert p.imag==0
            D={q:120*(DEN**2*(p*(q==sites)-polys[q][k])-p*R[q])-GAP*t*DEN**2*(120*(q==sites)-1) for q in words}
            for m,n in product([1,-1],repeat=2):
                Z=[[Gaussian()]*30 for _ in reps]
                for i,row in enumerate(entries):
                    for q,j,u,v in row:Z[j][i]+=m**u*n**v*D[q]
                assert all(Z[i][j]==Z[j][i].conjugate() for i in range(30) for j in range(30))
                F=fmpz_mat([[int(z.real) for z in row]+[int(-z.imag) for z in row] for row in Z]+
                           [[int(z.imag) for z in row]+[int(z.real) for z in row] for row in Z])
                assert all(x>=0 for x in (-F).charpoly().coeffs())
                count+=1
        print('interval',idx,'cut',A,'verified')
assert count==340
print('PASS',count,'regular representation PSD checks')
