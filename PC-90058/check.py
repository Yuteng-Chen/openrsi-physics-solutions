"""Regression tests, not a proof. Python 3.10+, NumPy, SymPy."""
import numpy as np
import sympy as S
from math import exp, tanh, cosh, sinh, expm1, sqrt

x,s,z,u,v=S.symbols('x s z u v', positive=True)
g=lambda s,x:(1-S.exp(-x*s))/(1-S.exp(-x))
def zero(t):
    assert S.simplify(S.expand(t.rewrite(S.exp))) == 0, t
zero(S.diff(g(s,x),x)/S.diff(g(s,x),s)-(g(1-s,x)-(1-s))/x)
zero(S.diff((g(v,z)-v)/z,v,2)+z*S.exp(-z*v)/(1-S.exp(-z)))
zero(2*g(S.Rational(1,2),x)-1-S.tanh(x/4))
pp=1/(1+S.exp(z*(1-2*u)))
zero(S.diff(u+(1-2*u)*pp,u)-(1-2*pp+2*z*(1-2*u)*pp*(1-pp)))
a0,b0=S.symbols('a0 b0', positive=True)
a,b=a0**2,b0**2
q=(1-a)/(b-a)
p=b*q
zero((b0*q+a0*(1-q))-(1+a0*b0)/(a0+b0))
zero((p-q)-(b0/a0+a0/b0-a0*b0-1/(a0*b0))/(b0/a0-a0/b0))
zero((p+q-1)+(a0*b0-1/(a0*b0))/(b0/a0-a0/b0))
zero(1-S.tanh(x/2)*S.tanh(x/4)-1/S.cosh(x/2))
print('PASS 8 symbolic identities')
rng=np.random.default_rng(90058)
def draw(n):
    m=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    a=m@m.conj().T+0.3*np.eye(n)
    return a/a.trace().real
def norm(a):
    return np.abs(np.linalg.eigvalsh(a)).sum()/2
def run(r,b,exact=False):
    R,U=np.linalg.eigh(r)
    B,V=np.linalg.eigh(b)
    assert min(R)>0 and min(B)>0
    W=abs(U.conj().T@V)**2
    inv=(V*B**-.5)@V.conj().T
    ab=np.linalg.eigvalsh(inv@r@inv)
    a,c=ab[0],ab[-1]
    w=np.log(c/a)/2
    t=norm(r-b)
    m=tanh(w/2)
    h=tanh(w/4)
    assert t<=m+1e-9
    def gap(s):
        return (R**s)@W@(B**(1-s))
    lo,hi=0.,1.
    for _ in range(65):
        mid=(lo+hi)/2
        if (R**mid)@(W*np.log(R[:,None]/B[None,:]))@(B**(1-mid))>0:
            hi=mid
        else:lo=mid
    for s in [0,.015,.075,.2,.36,.5,.735,.9,.99,1,mid]:
        coeff=expm1(s*np.log(a))/(a-1)-expm1(s*np.log(c))/(c-1)
        assert 1-gap(s)<=t*coeff+2e-9 and coeff<=h+2e-9
        if exact:assert abs(1-gap(s)-t*coeff)<2e-9
    if exact:assert abs(gap(mid)-(1-t*h))<2e-9
    eps=max(0,(gap(mid)-1/cosh(w/2))/h)
    plus=(r-a*b)/(1-a)
    minus=(c*b-r)/(c-1)
    e,M=np.linalg.eigh(plus-minus)
    def proj(Z,P):
        C=P@P.conj().T
        A=C@Z@C
        return A/A.trace().real
    F=proj(plus,M[:,e>=0])
    G=proj(minus,M[:,e<0])
    alpha=(1+m)/2
    lhs=norm(r-alpha*F-(1-alpha)*G)+norm(b-alpha*G-(1-alpha)*F)
    assert lhs<=sqrt(eps**2+2*eps/sinh(w))+sqrt(2*eps/m)+2e-8
for n in (2,3,4,7,13):
    for _ in range(80):run(draw(n),draw(n))
print('PASS 400 complex matrix pairs, 11 orders per pair including numerical minimizer')
for w in (.1,.5,1.,2.,4.,8.):
    p=(1+tanh(w/2))/2
    for u in (.01,.1,.5,.82,.99,1.):
        rr=[p*u,(1-p)*u]; bb=rr[::-1]
        if u<1:rr.append(1-u);bb.append(1-u)
        run(np.diag(rr),np.diag(bb),True)
    for z in (1e-3,.01,.1,.25,.6):
        v=np.array([z,sqrt(1-z*z)])
        y=np.outer(v,v)
        f=np.diag([1.,0.])
        run(p*f+(1-p)*y,p*y+(1-p)*f)
    for c in (.0001,.001,.01,.05):
        a=exp(c-w);b=exp(c+w)
        q=(1-a)/(b-a);p=b*q
        run(np.diag([p,1-p]),np.diag([q,1-q]))
        assert abs(sqrt(p*q)+sqrt((1-p)*(1-q))-cosh(c/2)/cosh(w/2))<1e-11
print('PASS 36 exact-envelope examples, 30 nonorthogonal mixtures and 24 imbalance tests')

# Half-order supplement. Check the derivative and branch comparison exactly.
y,t,D,k=S.symbols('y t D k',positive=True)
num=1+x-(1-y)*(x*x+t)
den2=1+2*x+y*(x*x+t)
assert S.expand(S.diff(num,x)*den2-num*S.diff(den2,x)/2
                -(t-(1-y)*(x+3*x*x+y*x**3+y*t*x)))==0
first=1-k**2*(D**2-1)/(D*(D+k))
other2=1-k*(D**2-1)/D**2
factor=(D**2-1)*k*(1-k)/(D**2*(D+k)**2)*(D**2+(2*D-D**2)*k+(1-D**2)*k**2)
assert S.cancel(first**2-other2-factor)==0
print('PASS 2 extra symbolic identities for the qubit supplement')
