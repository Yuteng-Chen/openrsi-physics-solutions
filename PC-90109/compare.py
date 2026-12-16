"""Test the closed spectrum against the subset recurrence for 4 <= q <= 100."""
from spectrum import spectrum, power, F, C
if not __debug__:raise RuntimeError("enable assertions")
total=0
for q in range(4,101):
    values={(k,r):x for k,r,x in spectrum(q)}
    assert values.pop((0,1))==1
    for k in range(1,q):
        prev=0
        last=min(k+1,q-k)
        for r in range(1,last+1):
            a=F(q*C(q,r-1)*((q+1)*k-(r-1)*(q-r+1)),k*(q-k)*C(q,k))
            assert values.pop((k,r))==a and a>prev
            prev=a
            total+=1
        if 2*k<q:
            assert a==F(q*(k+1),q-k)
        else:
            assert a==F(q*(k*k+3*k+1-q),k*(k+1))<=q+1
            assert power(q,k,a)**2<=F(q+1,4)**q
    assert not values
print('PASS',total,'nonconstant spectral coefficients for q=4 through 100')
