"""Exact coefficients of the rank-two Fourier plus one auxiliary family."""
from math import comb as C
from fractions import Fraction as F
def spectrum(q):
    n=q+1
    for k in range(q):
        m=k+1
        c=[]
        d=[F((-1)**l*q*C(q-l,l)*C(q-2*l,k-l),q-l) for l in range(min(k,q-k)+1)]
        for j in range(1+min(m,n-m)):
            b=sum(x*C(m-l,j) for l,x in enumerate(d))
            b-=sum(v*C(m-r,j-r)*C(n-j-r,m-j) for r,v in enumerate(c))
            c.append(b/C(n-2*j,m-j))
        assert min(c)>=0 and sum(c)==C(q,k)
        if k:assert not c[0]
        for r,v in enumerate(c[1:],1):
            if v:yield k,r,n*v/(C(n,r)-C(n,r-1))
def power(q,k,a):
    if not k:return a**q
    return (a*F(q-k,q))**q*F(k,(q+1)*(q-k))**k
if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    for q in list(range(4,31))+[40,50,60,80,100]:
        data=list(spectrum(q))
        for j in range(1,(q-1)//2+1):
            assert (j,j+1,F(q*(j+1),q-j)) in data
        k,r,a=max(data,key=lambda t:power(q,t[0],t[2]))
        if q==5:
            assert (k,r,a)==(2,3,5)
            assert power(q,k,a)==3
            assert max(power(q,b,x) for b,c,x in data if c<=2)==F(4,3)
        if q>=5:assert power(q,k,a)>F(2**q,q*q-1)
        if q==15:assert power(q,k,a)>2**q
        print('n',q+1,'k',k,'r',r,'a',a,'ratio (display only)',float(power(q,k,a))**(1/q))
    print('PASS rational spectral comparisons')
