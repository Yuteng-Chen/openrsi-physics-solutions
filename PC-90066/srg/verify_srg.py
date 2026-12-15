"""Pure integer/rational check for edge-pattern fits on primitive SRGs.
No graph catalogue, floating point arithmetic, external packages or SDP solver.
"""
from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache
if not __debug__: raise RuntimeError("Assertions required")
S=10**19
def root(n):
    a=isqrt(n*S*S)
    return Q(a,S),Q(a+int(a*a!=n*S*S),S)
def parameters(N):
    for n in range(5,N+1):
        for k in range(2,n-1):
            if n*k%2:continue
            for l in range(k-1):
                m,z=divmod(k*(k-l-1),n-k-1)
                if z or not 0<m<k or n*k*l%6:continue
                if n-2*k+l<=0 or n-2*k+m-2<0:continue
                D=(l-m)**2+4*(k-m)
                T=2*k+(n-1)*(l-m)
                a=isqrt(D)
                if a*a!=D:
                    if T or n%2==0:continue
                    f=(n-1)//2
                else:
                    f,z=divmod((n-1)*a-T,2*a)
                    if z:continue
                g=n-1-f
                h=min(f,g)
                if h<=0 or h*(h+3)<2*n:continue
                lo,hi=root(D)
                yield n,k,l,m,f,g,((lo+l-m)/2,(hi+l-m)/2),((lo-l+m)/2,(hi-l+m)/2)

def terms(data):
    n,k,l,m,f,g,(r,R),(t,T)=data
    assert 0<r<=R<k and 0<t<=T<k
    # Each entry is multiplicity and interval for |lambda_i| * distance_ij.
    xa=(1,k/R-1,k/r-1)
    xb=(1,1+k/T,1+k/t)
    xc=(-1,k/T+k/R,k/t+k/r)
    ya=(f,1-R/k,1-r/k)
    yb=(-f,r/T+r/k,R/t+R/k)
    yc=(f,1+r/T,1+R/t)
    za=(-g,t/R-t/k,T/r-T/k)
    zb=(g,1+t/k,1+T/k)
    zc=(g,1+t/R,1+T/r)
    return [(0,[ya,zb]),(2*(k/R-1),[xa,zc]),(0,[xb,yc]),
            (0,[xa,xb,xc,ya,yb,yc,za,zb,zc])]

# Values below and above x^(j/M), in units of 1/S. M is a power of two.
@lru_cache(maxsize=20000)
def grid(x,M):
    assert x>0 and M>=2 and M&(M-1)==0
    l=x.numerator*S//x.denominator
    u=l+1
    m=M
    while m>1:
        l=isqrt(l*S)
        u=isqrt(u*S)+1
        m//=2
    low=[S];high=[S]
    for _ in range(M//2):
        low.append(low[-1]*l//S)
        high.append((high[-1]*u+S-1)//S)
    return low,high

def check(data,M):
    n,k,l,m,f,g,rs,(t,T)=data
    lo,hi=1+k/T,1+k/t
    for v,(base,ts) in enumerate(terms(data)):
        pos=[]
        for coef,a,b in ts:
            assert 0<a<=b
            x=lo/b if coef>0 else hi/a
            L,U=grid(x,M)
            # At zero log(x) >= M (1 - x^(-1/M)).
            slopes=[Q(M*(L[1]-S),L[1])]
            slopes.extend(Q(M*((L if coef>0 else U)[j]-S),S*j) for j in range(1,M//2+1))
            pos.append((coef,a,b,slopes))
        for j in range(M//2):
            bound=Q(base)*M/(j+1)
            for coef,a,b,slopes in pos:
                z=coef*slopes[j if coef>0 else j+1]
                bound+=z*(a if z>=0 else b)
            if bound<=0:return False,v,j
    return True,None,None
if __name__=='__main__':
    counts={}
    items=list(parameters(111))
    assert len(items)==177
    for row in items:
        for M in [2,4,8,16,32,64,128,256,512]:
            ok,v,j=check(row,M)
            if ok:break
        assert ok,(row,v,j)
        counts[M]=counts.get(M,0)+1
        print(row[:6],"M",M)
    print("PASS",len(items),"candidate parameter sets, meshes",counts)
