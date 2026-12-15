"""Exact integer verification of PC-90066 obstruction. Python 3, no dependencies."""
import json
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from orbits import P,polar,cover
if not __debug__:
 raise RuntimeError("Assertions must be enabled")

def posdef(M):
 """Symmetric fraction-free elimination with positive pivot checks."""
 n=len(M)
 old=1
 for k in range(n):
  R=M[k]
  pivot=R[k]
  assert pivot>0
  for i in range(k+1,n):
   row=M[i]
   c=R[i]
   for j in range(i,n):
    a,b=divmod(pivot*row[j]-c*R[j],old)
    assert b==0
    row[j]=a
  old=pivot

A=[[int(i!=j and polar(u,v)==0) for j,v in enumerate(P)] for i,u in enumerate(P)]
assert all(sum(row)==30 for row in A)
assert all(sum(x*y for x,y in zip(A[i],A[j]))==10-8*A[i][j] for i,j in combinations(range(112),2))
tests=json.loads(Path(__file__).with_name("dual.json").read_text())
cover(d for d,weights in tests)
print("All",comb(112,4),"deletions covered by",len(tests),"rooted tests")
for d,weights in tests:
 assert len(set(d))==4 and all(type(i)==int and 0<=i<112 for i in d)
 assert all(type(x)==int for x in weights)
 keep=[i for i in range(112) if i not in d]
 M=[[270450*(i==j)-10000 for j in keep] for i in keep]
 e=0
 for i,j in combinations(range(108),2):
  if A[keep[i]][keep[j]]:
   M[i][j]+=weights[e]
   M[j][i]+=weights[e]
   e+=1
 assert e==len(weights)
 posdef(M)
 print("positive",d,e,flush=True)
# The spectral lower estimate uses no numerical eigenvalues.
for k in range(7):
 s=Q(121,9)+Q(k,108)
 assert 348-12*s-s*s+Q(k,2)<=Q(27,4)
r,u=Q(244948,100000),Q(1843,1000)
assert r*r<6 and u*u<Q(17,5) and Q(13,5)**2>Q(27,4)
a=21*r+Q(11,3)-Q(41,9)/(2*r)-Q(27,4)/(2*r*(r+u)**2)
# Endpoint and uniform constants of the corrected two-regime argument.
assert 116*220**2>22*271**2
assert 22*116**12*220**11<86**13*271**11
assert 21*39**13<100*35**13 and 271*52**13<1080*47**13
assert Q(14,101)-Q(2,39)>=Q(2,25) and Q(15,100)<=Q(3,20)
assert 86*Q(4,3)-101*Q(2,3)>=34
assert -15*Q(5,3)+100*Q(2,3)*(1-Q(4,39))>=34
assert Q(184,3)-Q(23,25)*244-Q(3,20)*Q(29,2)+34*Q(13,14)>=-135
assert a>0 and a*a>108*Q(271,10)
print("PASS: theta < 27.045, affine-factor certificate cost > 27.1")
