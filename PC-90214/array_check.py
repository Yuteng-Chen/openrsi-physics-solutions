"""Exact grid obstructions. Use python-flint 0.9.0."""
from flint import fmpz_poly as P
from functools import cache
import sys,time
x=P([0,1])
@cache
def paths(n):
    if n==0:return (0,)
    if n==1:return (0,1)
    return paths(n-1)+tuple(i+(1<<(n-1)) for i in paths(n-2))
def compatibility(n, a):
    if n==0:return a
    # entries in a are already weighted
    b=len(paths(n-1))
    k=len(a)-b
    s=[v+w for v,w in zip(a,a[b:])]+a[k:b]
    if n==1:return [s[0],a[0]]
    return compatibility(n-1,s)+compatibility(n-2,[v+w for v,w in zip(a,a[k:b])]+a[b-k:k])
def polynomials(j):
    @cache
    def column(pattern):
        if not pattern:return {0:P(1)}
        ch=pattern[0]
        after=column(pattern[1:])
        # row t=-1 is bit 0. A trailing column starts later.
        shift= j+1-len(pattern) if ch=='-' else 0
        h=j+1-shift
        allowed={'0':(0,), '1':(2,), 'y':(1,), '*':(0,2), '-':None}[ch]
        weights=[]
        for a in paths(h):
            if allowed is not None and a%4 not in allowed:weights.append(P());continue
            bits=a<<shift
            weights.append(after.get(bits,after[0] if len(after)==1 else None).left_shift(a.bit_count()))
        compat=dict(zip(paths(h),compatibility(h,weights),strict=True))
        # All earlier columns start at time shift-1 or -1.
        low=max(0,shift-1)
        mask=(1<<h)-1
        return {b<<low:compat[((b<<(low+2))>>shift)&mask] for b in paths(j+1-low)}
    def p(w):
        pat=''.join({'j':'0','e':'1','f':'y*','g':'yy*'}[i] for i in w)
        return column(pat+'-'*(j-1))[0]
    return p,column
def check(j):
    p,table=polynomials(j)
    one,J,JJ=p(''),p('j'),p('jj')
    U,V,W=p('f')/x,p('g')/x**2,p('ff')/x**2
    pos=(x+2)**2*U*W+(2*x*x+4*x+1)*V*V
    unit=x*(x+2)*U*U*JJ-(1-x)*(x*x+3*x+1)*U*V*J-x*(2*x+1)*V*V*one
    pre='e' if j%2 else ''
    a,b,c=(p(pre+w) for w in ('f','g','ff'))
    monic=(2*x*x+4*x+1)*b*b+x*(x+2)**2*a*c
    if pos[0]!=5 or min(pos.coeffs())<0 or unit[0]!=-1 or monic.leading_coefficient()!=1:raise ValueError('extremal coefficient')
    g=unit.gcd(pos).gcd(monic)
    for poly in (x,x+1):
        while g%poly==0:g=g//poly
    table.cache_clear()
    return g
if __name__=='__main__':
    for j in range(1,int(sys.argv[1])+1):
        start=time.monotonic()
        g=check(j)
        print('j',j,'r',j+10,'residual',g,'seconds',round(time.monotonic()-start,3),flush=True)
