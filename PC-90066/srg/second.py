"""Independent Arb check with one uniform mesh. Requires python-flint 0.9.0."""
import math
from flint import arb,ctx
ctx.prec=160
if not __debug__: raise RuntimeError("Run with assertions enabled")
def candidates():
    for n in range(5,112):
        for k in range(2,n-2):
            # Enumerate mu instead of lambda.
            for mu in range(1,k):
                L,z=divmod((n-k-1)*mu,k)
                lam=k-1-L
                if z or lam<0 or 2*k-lam>=n or 2*k-mu+2>n:continue
                if (k*n)%2 or (k*n*lam)%6:continue
                a=lam-mu
                D=a*a+4*(k-mu)
                # The square of the trace equation allows testing f without square roots.
                for f in range(1,n-1):
                    g=n-1-f
                    if min(f*(f+3),g*(g+3))<2*n:continue
                    b=-2*k-(n-1)*a
                    if (f-g)**2*D!=b*b or (f-g)*b<0:continue
                    root=arb(D).sqrt()
                    yield (n,k,lam,mu,f,g),(arb(k),(a+root)/2,(a-root)/2)
def verify(rec,spec,M):
    n,k,lam,mu,f,g=rec
    H=1-spec[0]/spec[2]
    # Each row is a list (sign, spectral index for weight, pair for constraint).
    rows=[]
    for i in range(3):
        rows.append([(1,j,i,j) for j in range(3) if j!=i])
    rows.append([(1 if i in (j,l) else -1,i,j,l)
                 for i in range(3) for j in range(3) for l in range(j+1,3)])
    for idx,row in enumerate(rows):
        terms=[]
        for s,i,j,l in row:
            u=abs(spec[i]*(1/spec[j]-1/spec[l]))
            w=s*(1,f,g)[i]*u
            ell=(H/u).log()
            slopes=[ell]+[((ell*h/M).exp()-1)*M/h for h in range(1,M//2+1)]
            terms.append((w,s,slopes))
        b=2*(spec[0]/spec[1]-1) if idx==1 else arb(0)
        for h in range(M//2):
            margin=b*M/(h+1)+sum(w*v[h if s>0 else h+1] for w,s,v in terms)
            assert margin>0,(rec,idx,h,margin)
if __name__=='__main__':
    items=list(candidates())
    assert len(items)==177
    for rec,spec in items:verify(rec,spec,16)
    print('PASS: 177 parameter tuples, four inequalities each, eight cells each, 160-bit Arb')
