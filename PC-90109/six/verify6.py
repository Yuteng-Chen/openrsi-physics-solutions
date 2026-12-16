"""Certify the pole-pentagon family including nonuniform diagonal additions."""
from itertools import combinations, permutations
from math import comb
import numpy as np
from flint import fmpz_mat
if not __debug__: raise RuntimeError('Use Python with assertions enabled')

def weight(a,b,c,d):
 w=np.zeros((6,6),dtype=np.int64)
 for k in range(6):
  for i in range(k+1):
   for j in range(6-k):w[i+j,k]+=comb(k,i)*comb(5-k,j)*a**(k-i)*b**(5-k-j)*c**i*d**j
 return w

def rational(b,a):
 # Transform each orbit by the conjugates of 1,z,z^2,z^3.
 ids={tuple(w):k for k,w in enumerate(b)}
 T=np.zeros((len(b),len(b),5),dtype=np.int64)
 visited=set()
 for k,w in enumerate(b):
  if k in visited:continue
  inds=[]
  for s in (1,2,3,4):
   v=w.copy()
   for j in range(5):v[1+j*s%5]=w[1+j]
   inds.append(ids[tuple(v)])
  assert len(set(inds)) in (1,4)
  if len(set(inds))==1:T[k,k,0]=1
  else:
   for j,row in enumerate(inds):
    for l,col in enumerate(inds):T[row,col,((j+1)*l)%5]=1
  visited.update(inds)
 assert len(visited)==len(b)
 # T^* a T by cyclic convolution. Each row and column of T has <= 4 terms.
 assert np.max(abs(a))<=50000
 temp=np.zeros_like(a);out=np.zeros_like(a)
 for i,j,l in zip(*np.nonzero(T)):
  temp[:,j]+=np.roll(a[:,i],l,axis=2)
 for i,j,l in zip(*np.nonzero(T)):
  out[j]+=np.roll(temp[i],-l,axis=2)
 assert (out[:,:,:,1:]==out[:,:,:,1,None]).all()
 z=(out[:,:,:,0]-out[:,:,:,1]).transpose(2,0,1)
 assert (z==z.transpose(0,2,1)).all()
 return z


def numbers(sites,M=5):
 # coefficients in Z[t,z]/(z^5-1), using indices 0,...,4 for z
 q=np.array(list(permutations(range(len(sites)))))
 out=np.zeros((len(q),6,5),dtype=np.int64)
 out[:,0,0]=1
 for a,v in zip(out,q):
  for i,j in enumerate(v):
   u,w=sites[i],sites[j]
   if u and w:
    old=a.copy()
    a[0]=0
    a[1:]=old[:-1]
    a+=np.roll(old,w-u,axis=-1)
   elif u==0 and w>0:
    # The two transitions between anchor and ring contribute one factor t.
    a[1:]=a[:-1].copy()
    a[0]=0
 if len(sites)==6:
  p=out.sum(axis=0)
  assert (p[:,1:]==p[:,1,None]).all()
  assert list(p[:,0]-p[:,1])==[120,0,0,0,0,720]
 return q,out

def blocks(sites,M):
 qs,g=numbers(sites,M)
 n=len(sites)
 for m in range(1,n):
  words=sorted(set(permutations((0,)*(m-1)+tuple(range(1,n-m+1)))))
  b=np.array([(0,)+v for v in words])
  h=n**np.arange(n)
  ids=np.full(n**n,-1);ids[b@h]=np.arange(len(b))
  dest=ids[b[:,qs]@h]
  u,v=np.nonzero(dest>=0)
  a=np.zeros((len(b),len(b),M+1,M),dtype=np.int64)
  np.add.at(a,(dest[u,v],u),-g[v])
  r=np.arange(len(b))
  a[r,r]+=g.sum(axis=0)
  assert (a==a.swapaxes(0,1)[:,:,:,(-np.arange(M))%M]).all()
  yield m,b,a
def free(sites,M=5):
 qs,g=numbers(sites,M)
 n=len(sites)
 b=qs
 h=n**np.arange(n)
 ids=np.full(n**n,-1);ids[b@h]=np.arange(len(b))
 dest=ids[b[:,qs]@h]
 u,v=np.nonzero(dest>=0)
 a=np.zeros((len(b),len(b),M+1,M),dtype=np.int64)
 np.add.at(a,(dest[u,v],u),-g[v])
 r=np.arange(len(b))
 a[r,r]+=g.sum(axis=0)
 return b,a
def compress(b,a,anchor):
 if len(b)>=60:
  if not anchor:
   b=np.column_stack((np.zeros(len(b),int),b+1))
  return rational(b,a)
 # Congruence for the sum over the four primitive embeddings.
 z=np.empty((6,len(b),4,len(b),4),dtype=np.int64)
 for i in range(4):
  for j in range(4):
   z[:,:,i,:,j]=(5*a[:,:,:,(i-j)%5]-a.sum(axis=3)).transpose(2,0,1)
 return z.reshape(6,4*len(b),4*len(b))
def validate(z,cuts):
 assert not (z!=z.transpose(0,2,1)).any()
 assert np.max(abs(z))<2000000
 cache=set()
 for l,r in zip(cuts,cuts[1:]):
  W=weight(*l,*r)
  assert np.max(abs(W))<10000000
  for w in W:
   if tuple(w) in cache:continue
   cache.add(tuple(w))
   u=np.einsum('k,kij->ij',w,z)
   if not np.any(u):continue
   poly=fmpz_mat((-u).tolist()).charpoly()
   assert min(poly.coeffs())>=0,(l,r,w)
 return len(cache)
def execute():
 small=[(0,1),(1,2),(1,1),(2,1),(1,0)]
 big=[(0,1),(1,2),(3,5),(5,8),(7,11),(9,14),(2,3),(3,4),(1,1),(1,0)]
 total=0
 for size in range(1,6):
  for rest in combinations(range(1,6),size):
   if rest[0]!=1:continue
   # Only the lexicographically least rotation of each necklace.
   if any(tuple(sorted((i+j-1)%5+1 for i in rest))<rest for j in range(1,5)):continue
   for anchor in (True,False):
    sites=(0,)+rest if anchor else rest
    if len(sites)==1:continue
    group=blocks(sites,5) if anchor else [(0,*free(sites))]
    for m,b,a in group:
     if len(sites)==6:
      ii=np.arange(len(b));a[ii,ii,-1,0]-=2
     z=compress(b,a,anchor)
     count=validate(z,big if len(sites)==6 else small)
     print(sites,m,len(b),len(z[0]),count,flush=True)
     total+=count
 assert total==671
 print('PASS: 671 distinct coefficient tests across 26 blocks, including zero coefficients.')
if __name__=='__main__': execute()
