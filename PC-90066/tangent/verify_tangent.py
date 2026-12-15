"""Exact linear rigidity tests. Python 3.10+, python-flint 0.9.0, NumPy 2.
Run with assertions enabled. No floating point calculations are used.
"""
import json,sys
from pathlib import Path
import numpy as np
from flint import nmod_mat
src=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(src))
from orbits import polar,P
if not __debug__: raise RuntimeError("Assertions required")

def check(d,p,second):
    pts=[v for i,v in enumerate(P) if i not in d]
    n=len(pts)
    M=np.array([[2 if i==j else -1 if not polar(x,y) else 0 for j,y in enumerate(pts)]for i,x in enumerate(pts)],dtype=np.int64)
    assert n==108 and (M<0).sum(axis=1).min()>=26
    F=nmod_mat(M.tolist(),p)
    assert F.rank()==22
    if second:
        # Independent Schur complement test. Choose pivot columns of 2F.
        rref,_=F.rref()
        B=[next(i for i,a in enumerate(row) if a) for row in rref.tolist()[:22]]
        C=[i for i in range(n) if i not in B]
        T=nmod_mat(M[np.ix_(B,B)].tolist(),p).inv()*nmod_mat(M[np.ix_(B,C)].tolist(),p)
        K=np.zeros((n,86),dtype=np.int64)
        K[B,:]=-np.array(T.tolist(),dtype=np.int64)
        K[C,:]=np.eye(86,dtype=np.int64)
    else:
        K0,h=F.nullspace()
        assert h==86
        K=np.array(K0.tolist(),dtype=np.int64)[:,:h]
    assert (M@K%p==0).all() and nmod_mat(K.tolist(),p).rank()==86
    for sign in [1,-1]:
        i,j=np.nonzero(np.triu(M<0,1))
        m=len(i)
        a,b=np.triu_indices(86,0 if sign==1 else 1)
        if second:
            # Each C-C edge gives one separate unit pivot. Remove its row and column.
            mask=np.isin(i,B)|np.isin(j,B)
            i,j=i[mask],j[mask]
            keep=M[np.array(C)[a],np.array(C)[b]]!=-1
            a,b=a[keep],b[keep]
            assert len(i)==m-(~keep).sum()
        R=(K[i][:,a]*K[j][:,b]+sign*K[j][:,a]*K[i][:,b])%p
        rk=nmod_mat(R.tolist(),p).rank()+(m-len(i))
        assert m-rk==(0 if sign==1 else 107)
        print(d,sign,m,m-rk,flush=True)
if __name__=='__main__':
    second='--schur' in sys.argv
    ds=json.loads((src/'dual.json').read_text())
    assert len(ds)==34
    for d,_ in ds: check(d,1009 if second else 101,second)
    print('PASS: 34 rooted representatives, nullities 0 and 107. Prime',1009 if second else 101)
