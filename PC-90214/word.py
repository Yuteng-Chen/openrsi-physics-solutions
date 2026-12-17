"""Direct word transition for small independent diagnostics. J=-1, E=-2, F_k=k."""
from flint import fmpz_poly as P
from functools import cache
x=P([0,1])
@cache
def trans(w):
    if not w:return [((0,),0)]
    if w[0]==0:return trans((-1,)+w[1:])+trans((-2,)+w[1:])
    if w[0]==-2:return [((a[0]+1,)+a[1:],b) for a,b in trans(w[1:])]
    if w[0]==-1:return [((0,)+a,b) for a,b in trans(w[1:])]
    k=w[0];out=[]
    for e in (-1,-2):
        out+=[((0,)+(-1,)*(k-(e==-2))+a,b+k) for a,b in trans(w[1:] if e==-1 else (-2,)+w[1:])]
    return out
@cache
def F(j,w):
    if j==0:return P() if -2 in w else x**sum(max(0,i) for i in w)
    return sum(x**b*F(j-1,a) for a,b in trans(w))
