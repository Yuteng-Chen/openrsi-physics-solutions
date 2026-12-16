"""Check the ring-to-auxiliary step using Schubr, Thm 11.6, Eq. (11b).

Use only exact integers and fractions. The input g is defined with FALLING
factorials. Compare both the ring weight and the final answer, counting
all nonconstant (q,k,r) branches. No optical or spectral data files needed.
"""
from fractions import Fraction as F
from math import comb, perm

if not __debug__:
    raise RuntimeError('enable assertions')

def dimension(n, r):
    return comb(n,r)-comb(n,r-1)

def ring(q,k,j):
    # Schubr's q-by-q circulant (q is called n in that paper).
    m=min(k,q-k)
    g=F(q*perm(m-1,m-j),(q-j)*perm(q-j-1,m-j))
    assert g==F(q*comb(q-1,j-1),(q-k)*comb(q-1,k-1))
    return g*dimension(q,j)

def check(q,k):
    weight=[F(0)]*(min(k+1,q-k)+1)
    for j in range(1,1+min(k,q-k)):
        mass=ring(q,k,j)
        # A ring type j contributes to types j and j+1.
        weight[j]+=mass*F(k-j+1,q+1-2*j)
        if q-k>j:
            weight[j+1]+=mass*F(q-k-j,q+1-2*j)
    assert sum(weight)==comb(q,k)
    for r in range(1,len(weight)):
        a=(q+1)*weight[r]/dimension(q+1,r)
        assert a==F(q*comb(q,r-1)*((q+1)*k-(r-1)*(q-r+1)),k*(q-k)*comb(q,k))
        if (q,k,r)==(5,2,3):
            assert a==5 and a*perm(5,5)==600
            print('q=5 k=2 r=3  physical ratio = 5 t^2 / (1 + 6 t^5)')
    return len(weight)-1

if __name__=='__main__':
    total=sum(check(q,k) for q in range(2,101) for k in range(1,q))
    print('PASS Schubr (11b) to one auxiliary photon, q=2..100,',total,'nonconstant branches')
