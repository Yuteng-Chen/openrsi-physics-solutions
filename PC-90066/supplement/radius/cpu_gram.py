"""Recheck the 68 bounds independently of GPU logs. Run with Python 3 and NumPy."""
import numpy as np, json
from orbits import P,polar
from itertools import combinations,permutations
def determinant(a):
    return sum((-1)**sum(i>j for i,j in combinations(p,2))*int(np.prod([a[i,j] for i,j in enumerate(p)])) for p in permutations(range(len(a))))
def check(delete):
    keep=[i for i in range(112) if i not in delete]
    ids=keep+delete
    A=np.array([[int(i!=j and not polar(P[i],P[j])) for i in ids] for j in ids],dtype=np.int64)
    K=140*np.eye(112,dtype=np.int64)+14*A-5
    assert np.array_equal(K@K,168*K) and not ((2*np.eye(112,dtype=np.int64)-A)@K).any()
    B=K[-4:,-4:];den=determinant(B)
    assert 0<den<2**30
    adj=np.array([[(-1)**(i+j)*determinant(np.delete(np.delete(B,i,axis=0),j,axis=1)) for j in range(4)] for i in range(4)])
    assert np.array_equal(B@adj,den*np.eye(4,dtype=np.int64))
    N=K[:-4,:-4]*den-K[:-4,-4:]@adj@K[-4:,:-4]
    q=168*den
    assert abs(N).max()<=q and N.trace()==86*q
    R=2**20
    Q=(N*R+q//2)//q
    assert abs(Q*q-N*R).max()*2<=q
    i,j=np.where(np.triu(A[:-4,:-4],1))
    m=len(i)
    U=np.zeros((108,m),dtype=np.int64)
    U[i,np.arange(m)]=1; U[j,np.arange(m)]=-1
    for s in (1,-1):
        H=Q[np.ix_(i,i)]*Q[np.ix_(j,j)]+s*Q[np.ix_(i,j)]*Q[np.ix_(j,i)]
        if s==-1:H+=(U[i,:]-U[j,:])*(R*R//32)
        H.flat[::m+1]-=108*2**30
        L=np.rint(np.linalg.cholesky(H-np.eye(m)*2**31))
        assert np.isfinite(L).all() and abs(L).max()<=2**21
        assert m<=1566 and m*2**42<2**53
        # Dot products of these integers are exactly representable in binary64.
        W=H-(L@L.T).astype(np.int64)
        assert np.array_equal(W,W.T) and abs(W).max()<2**38
        slack=(2*W.diagonal()-abs(W).sum(1)).min()
        assert slack>0
        yield int(slack)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    ds=json.load(open('cases.json'))
    assert len(ds)==34
    for j,d in enumerate(ds):print(j,d,*check(d),flush=True)
    print('PASS: both Gram bounds >= 108/1024 on 34 representatives.')
