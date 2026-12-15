from orbits import P,polar,allorbits
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
import json
A=np.array([[int(i!=j and polar(u,v)==0) for j,v in enumerate(P)] for i,u in enumerate(P)])
ds=[(0,*orb[0]) for orb in allorbits()]
out=[]
for d in ds:
 H=np.delete(np.delete(A,d,0),d,1)
 n=len(H)
 r,c=np.where(np.triu(H,1))
 V=cp.Variable(len(r))
 t=cp.Variable()
 T=cp.reshape(sp.coo_matrix((np.ones(len(r)),(r*n+c,np.arange(len(r)))),shape=(n*n,len(r)))@V,(n,n),order='C')
 prob=cp.Problem(cp.Minimize(t),[t*np.eye(n)+T+T.T-1>>0])
 prob.solve(solver='SCS',eps=6e-6)
 ints=np.rint(V.value*10000).astype(int)
 Y=np.zeros((n,n));Y[r,c]=ints/10000
 l=np.linalg.eigvalsh(1-Y-Y.T)[-1]
 print(d,t.value,l,flush=True)
 out.append([d,ints.tolist()])
 json.dump(out,open('dual.json','w'),separators=(',',':'))
