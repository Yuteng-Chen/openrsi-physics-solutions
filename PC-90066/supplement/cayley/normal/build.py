"""Compute rational conjugacy classes and certify their joint spectra by exact action."""
import numpy as np,gzip,math,json
from collections import Counter
from functools import lru_cache
@lru_cache(None)
def units(n):return np.array([x for x in range(1,n+1) if math.gcd(x,n)==1])
def groups():
    with gzip.open('groups.txt.gz','rt') as src:
        for line in src:
            n,j,x=line.split(' ',2)
            n=int(n);j=int(j)
            M=np.fromstring(x.strip()[1:-1],dtype=np.int64,sep=',').reshape(n,n)-1
            assert not np.array_equal(M,M.T)
            I=np.arange(n)
            assert np.all(np.sort(M,axis=1)==I) and np.all(np.sort(M,axis=0)==I[:,None])
            assert (M[0]==I).all() and (M[:,0]==I).all()
            # Every left translation respects the right action. Checking generators suffices.
            S={0}
            for a in range(1,n):
                if a in S:continue
                assert np.array_equal(M[M[a]],M[a,M])
                old=len(S)
                S.add(a)
                while old<len(S):
                    old=len(S);idx=list(S)
                    S.update(np.unique(M[np.ix_(idx,idx)]).tolist())
            yield n,j,M
def partition(M):
    n=len(M)
    inv=np.argmin(M,axis=1)
    powers=[np.zeros(n,dtype=np.int64)]
    for k in range(n):powers.append(M[powers[-1],np.arange(n)])
    assert (powers[-1]==0).all()
    conj=M[M[inv,:],np.arange(n)[:,None]]
    small=conj.min(0)
    first=small[np.array(powers)[units(n)]].min(0)
    _,p=np.unique(first,return_inverse=True)
    p=p.ravel()
    assert np.array_equal(p,p[inv]) and (p[conj]==p).all()
    return p[M[inv,:]],p
def spectral(B,p):
    r=max(p)+1;n=len(p)
    mats=(B[None,:,:]==np.arange(r)[:,None,None]).astype(np.int64)
    v=np.bincount(p)
    rng=np.random.default_rng(12900)
    # Floating spectral proposal only. Check a complete orthogonal eigenbasis of the radial algebra.
    for attempt in range(8):
        mat=np.tensordot(rng.normal(size=r),mats,axes=1)
        e,W=np.linalg.eigh(mat)
        Y=((W.T@mats)*W.T).sum(-1).T
        if np.max(abs(Y-np.rint(Y)))>1e-6:continue
        A,idx,f=np.unique(Y.round().astype(np.int64),axis=0,return_index=True,return_counts=True)
        if len(A)!=r:continue
        sort=np.argsort(-A.sum(1),kind='stable')
        A=A[sort];f=f[sort]
        if np.array_equal((A.T*f)@A,np.diag(n*v)):break
    else:raise ValueError('joint spectral proposal failed')
    check(B,p,A,f)
    return A.tolist(),f.tolist()
def check(B,p,A,f):
    v=np.bincount(p);n=len(B);r=len(v)
    assert np.array_equal((A.T*f)@A,np.diag(n*v))
    assert (A[0]==v).all() and (A[:,0]==1).all() and sum(f)==n and f[0]==1
    # C_{mu,nu}^tau from the first row of the product of two relation matrices.
    left=(p==np.arange(r)[:,None]).astype(np.int64)
    ind=np.unique(p,return_index=True)[1]
    C=(left@(B[:,ind,None]==np.arange(r)).reshape(n,-1)).reshape(r,r,r)
    assert np.array_equal(np.einsum('it,mtv->imv',A,C),A[:,:,None]*A[:,None,:])
if __name__=='__main__':
    d=Counter();data=[]
    for n,j,M in groups():
        B,p=partition(M)
        A,f=spectral(B,p)
        d[len(f)]+=1;data.append([f'Full_{n}-{j}',A,f])
    json.dump(data,open('all.json','w'),separators=(',',':'))
    print(len(data),sorted(d.items()))
