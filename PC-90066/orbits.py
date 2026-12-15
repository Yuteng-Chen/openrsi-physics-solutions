"""Certify deletion classes by finite-field reflections. Python 3 standard library."""
from itertools import combinations,product

def form(v):
 a,b,c,d,e,f=v
 return (a*b+c*d+e*e+f*f)%3

def polar(v,w):
 a,b,c,d,e,f=v
 g,h,i,j,k,l=w
 return (a*h+b*g+c*j+d*i-e*k-f*l)%3

def norm(v):
 t=next(x for x in v if x)
 return tuple((t*x)%3 for x in v)

allpts=list(product(range(3),repeat=6))
P=[v for v in allpts if form(v)==0 and next((x for x in v if x),0)==1]
assert len(P)==112
def refl(z):
 t=form(z)
 assert t
 Q=[P.index(norm(tuple((x-t*polar(u,z)*y)%3 for x,y in zip(u,z)))) for u in P]
 assert sorted(Q)==list(range(112))
 return Q
def allorbits():
 maps=[refl(z) for z in allpts if form(z) and norm(z)==z and polar(z,P[0])==0]
 print('stabilizing maps',len(maps))
 seen=set()
 orbits=[]
 for s in combinations(range(1,112),3):
  if s in seen: continue
  stack=[s]; seen.add(s)
  j=0
  while j<len(stack):
   x,y,z=stack[j]; j+=1
   for m in maps:
    t=tuple(sorted([m[x],m[y],m[z]]))
    if t not in seen:seen.add(t);stack.append(t)
  orbits.append(stack)
  print('orbit',s,len(stack),flush=True)
 return orbits
def tozero(i):
 if i==0:return list(range(112))
 if polar(P[i],P[0])!=0:
  m=refl(tuple((a-b)%3 for a,b in zip(P[i],P[0])))
 else:
  j=next(k for k,p in enumerate(P) if polar(P[i],p) and polar(p,P[0]))
  m1=refl(tuple((a-b)%3 for a,b in zip(P[i],P[j])))
  m2=tozero(j)
  m=[m2[m1[k]] for k in range(112)]
 assert m[i]==0
 return m
def cover(tests):
 for i in range(112):assert tozero(i)[i]==0
 starts=set()
 for d in tests:
  for i in d:
   m=tozero(i)
   starts.add(tuple(sorted(m[j] for j in d if j!=i)))
 missing=[(0,*orb[0]) for orb in allorbits() if starts.isdisjoint(orb)]
 print('uncovered',missing)
 assert not missing
