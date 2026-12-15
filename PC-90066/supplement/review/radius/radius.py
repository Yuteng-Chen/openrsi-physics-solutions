"""Independent exact check for the 108/1024 Gram claim, no floating dot products."""
from pathlib import Path
import ctypes as c, sys, json, hashlib, scipy, sympy
from itertools import product
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import qr
from sympy import Matrix
if not __debug__: raise RuntimeError('Assertions must be enabled')
folder=Path(sys.argv[1]).resolve()
def data(name):return folder/name if name=="cases.json" else folder.parent.parent/name
print("Versions: Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__,"SymPy",sympy.__version__)
for fname in ["cases.json","dual.json"]:
    print(fname,hashlib.sha256(data(fname).read_bytes()).hexdigest())
cases=json.loads((folder/'cases.json').read_text())
assert len(cases)==34 and cases==[t[0] for t in json.loads(data('dual.json').read_text())]
lib=c.CDLL(str(Path(__file__).with_name('dot.so').resolve()))
lib.exactGram.argtypes=[c.c_int,c.c_void_p,c.c_void_p]
lib.exactGram.restype=c.c_int
def quad(x):
    a,b,c,d,e,f=x
    return (a*b+c*d+e*e+f*f)%3
pts=[x for x in product(range(3),repeat=6) if any(x) and not quad(x) and x<tuple((-v)%3 for v in x)]
A=np.array([[int(x!=y and quad(tuple(a+b for a,b in zip(x,y)))==0) for x in pts] for y in pts],dtype=np.int64)
assert A.shape==(112,112) and np.all(A.sum(axis=0)==30)
# Verify rooted coverage by checking permutations directly against adjacency.
loc={x:i for i,x in enumerate(pts)}
def reflect(z):
    def image(x):
        t=(quad(tuple(i+j for i,j in zip(x,z)))-quad(z))*quad(z)
        v=tuple((i-t*j)%3 for i,j in zip(x,z))
        return loc[min(v,tuple((-i)%3 for i in v))]
    p=[image(x) for x in pts]
    assert sorted(p)==list(range(112)) and np.array_equal(A,A[np.ix_(p,p)])
    return p
transforms=[reflect(x) for x in product(range(3),repeat=6) if quad(x) and x<tuple((-i)%3 for i in x)]
def size(seeds, maps):
    todo=list(seeds)
    reached=set(todo)
    while todo:
        x=todo.pop()
        for g in maps:
            y=tuple(sorted(g[i] for i in x))
            if y not in reached:
                reached.add(y)
                todo.append(y)
    return len(reached)
assert all(len(d)==4 and sorted(set(d))==d and d[0]==0 and d[-1]<112 for d in cases)
assert size([(0,)], transforms)==112
assert size([tuple(d[1:]) for d in cases],[g for g in transforms if not g[0]])==111*110*109//6
print("Rooted coverage passed. Checked",len(transforms),"adjacency-preserving permutations.")
scale=2**20
def project(T):
    # QR picks candidate columns. Verify the resulting projection exactly.
    inds=qr(T,pivoting=True,mode='economic')[2][:22]
    B=T[:,inds].astype(object)
    M=B.T@B
    adj,den=Matrix(M.tolist()).to_DM().inv_den()
    adj=np.array([[int(y) for y in row] for row in adj.to_Matrix().tolist()],dtype=object)
    den=int(den)
    assert den!=0 and np.array_equal(M@adj,den*np.eye(22,dtype=object))
    P=den*np.eye(108,dtype=object)-B@adj@B.T
    assert np.all((T.astype(object)@P)==0) and np.array_equal(P,P.T)
    assert P.trace()==86*den
    if den<0:P,den=-P,-den
    R=((2*scale*P+den)//(2*den)).astype(np.int64)
    assert int(abs(R).max())<=scale
    assert (2*abs(R.astype(object)*den-scale*P)).max()<=den
    return R
def run(delete):
    G=np.delete(np.delete(A,delete,axis=0),delete,axis=1)
    R=project(2*np.eye(108,dtype=np.int64)-G)
    i,j=np.where(np.triu(G,1))
    n=i.size
    assert 1560<=n<=1566
    def iq(x,y):return R[x[:,None],y[None,:]]
    def eq(x,y):return (x[:,None]==y[None,:]).astype(np.int64)
    main=iq(i,i)*iq(j,j)
    main.flat[::n+1]-=108*2**30
    cross=iq(i,j)*iq(j,i)
    slacks=[]
    for sign in [1,-1]:
        T=main+sign*cross
        if sign==-1:T+=2**35*(eq(i,i)+eq(j,j)-eq(i,j)-eq(j,i))
        # A different secondary shift from that used in the candidate.
        guess=T.astype(np.float64)
        guess.flat[::n+1]-=3*2**29
        F=np.rint(np.linalg.cholesky(guess))
        assert np.isfinite(F).all() and np.max(abs(F))<=2**21
        F=np.ascontiguousarray(F,dtype=np.int32)
        C=np.empty((n,n),dtype=np.int64)
        assert lib.exactGram(n,F.ctypes.data,C.ctypes.data)==0
        D=T-C
        assert np.array_equal(D,D.T) and abs(D).max()<2**40
        margin=2*D.diagonal()-abs(D).sum(axis=1)
        assert min(margin)>0
        slacks.append(int(min(margin)))
    return slacks
slacks=[]
for n,case in enumerate(cases):
    ans=run(case)
    slacks.extend(ans)
    print(n,case,*ans,flush=True)
print('PASS',len(slacks),'integer Gram tests; minimum margin',min(slacks))


# Independent checks of the analytical constants.
d=Q(3,4); m=Q(17,5); a=Q(8,25); eps=Q(108,2**21)
assert Q(108,1024)-2*eps-eps**2>a*a
assert d<m/2 and a-(1+a*a)*d/(2*(m-d))==Q(41,250)>Q(163,1000)
C=Q(205,1000)
assert C**2>Q(1,24) and Q(137,1000)**2>Q(9,484)
t=Q(1843,1000); v=Q(2449,1000)
assert t*t<m and v*v<6
assert 2*t*v*(t+v)*Q(26,1000)>1
assert (C+Q(137,1000))**2+Q(27,4)*Q(26,1000)**2<Q(35,100)**2
assert 64*Q(3,100)**2*(m-d)**3>1
assert C**2*d<Q(18,100)**2
assert Q(82,100)**2*Q(163,1000)>d*(Q(35,100)+Q(3,100)*d)**2
print('PASS: strict inequality at radius 3/4, rational comparisons verified.')
