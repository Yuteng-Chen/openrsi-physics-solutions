import numpy as np
from collections import Counter
import json,sys
def matrices(n,gens):
    # min-label propagation under permutations of unordered pairs
    ids=np.arange(n)
    assert np.all(np.sort(gens,axis=1)==ids)
    B=np.arange(n*n).reshape(n,n);B=np.minimum(B,B.T)
    p=(n*gens[:,:,None]+gens[:,None,:]).reshape(len(gens),n*n)
    B=B.ravel()
    while True:
        old=B
        B=np.minimum(B,B[p].min(axis=0))
        B=B[B]
        if np.array_equal(B,old):break
    B=np.unique(B,return_inverse=True)[1].reshape(n,n)
    r=B.max()+1
    assert np.array_equal(B==0,np.eye(n,dtype=bool))
    assert all(np.array_equal(B[np.ix_(g,g)],B) for g in gens)
    return B
def spectrum(B):
    n=len(B); r=int(B.max())+1
    if r==2 or r>18:return 'rank'
    Y=(B[None,:,:]==np.arange(r)[:,None,None]).astype(np.int64)
    if not (Y.sum(2)==Y[:,0,:].sum(1)[:,None]).all():raise ValueError
    val=Y[:,0].sum(1)
    W=Y[:,0]@Y
    idx=np.unique(B[0],return_index=True)[1]
    # W[j,i,x]=(A_i A_j)_{0x}. Check closure on every orbital.
    if not np.array_equal(W[:,:,idx][:,:,B[0]],W):return 'closure'
    if not np.array_equal(W,W.swapaxes(0,1)):return 'commute'
    rng=np.random.default_rng(1000+n)
    for _ in range(4):
        _,V=np.linalg.eigh(np.tensordot(rng.normal(size=r),Y,axes=1))
        A=((V.T@Y)*V.T).sum(-1).T
        if np.max(abs(A-A.round()))>1e-6:continue
        A,f=np.unique(A.round().astype(np.int64),axis=0,return_counts=True)
        if len(A)!=r:continue
        ix=np.argsort(-A.sum(1),kind='stable')
        A=A[ix];f=f[ix]
        assert np.array_equal(A[0],val) and (A[:,0]==1).all()
        assert np.array_equal((A.T*f)@A,np.diag(n*val))
        assert np.array_equal(np.einsum('ijt,at->aij',W[:,:,idx],A),A[:,:,None]*A[:,None,:])
        return A.tolist(),f.tolist()
    return 'spectrum'
def build():
    out=[];stats=Counter();log=[]
    for line in open('perm.txt'):
        n,j,x=line.split(' ',2);n=int(n)
        name=f'P{n}-{j}'
        B=matrices(n,np.array(json.loads(x))-1)
        result=spectrum(B)
        flag=result if type(result)==str else 'kept'
        stats[flag]+=1;log.append([name,int(B.max())+1,flag])
        if flag=='kept':out.append([name,*result])
    print(stats,Counter(len(f) for k,a,f in out),file=sys.stderr)
    json.dump(sorted(out,key=lambda x:-len(x[2])),open('tables.json','w'),separators=(',',':'))
    json.dump(log,open('filter.json','w'))
def generate():
    yield 'Control',[[1,30,81],[1,2,-3],[1,-10,9]],[1,90,21]
    yield from json.load(open('tables.json'))
if __name__=='__main__':
    build()
    for name,A,f in generate():print(name,sum(f),len(f),*f,*sum(A,[]))
