"""Independent Fock validation. Python 3.10+, standard library, assertions on.

No permutation representation, projection, or spectral recursion is used
to compute the actual spectra. All amplitudes are exact cyclotomic integers.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError('Enable assertions')


def partitions(n,limit):
    if n==0:
        yield ()
    for a in range(min(n,limit),0,-1):
        for t in partitions(n-a,a):
            yield (a,)+t


def words(count):
    if not sum(count):
        yield ()
    for j,c in enumerate(count):
        if c:
            left=list(count)
            left[j]-=1
            for w in words(left):
                yield (j,)+w


def divide(a,b):
    """Polynomial long division by a monic integral polynomial."""
    a=list(a)
    quot=[0]*max(0,len(a)-len(b)+1)
    assert b[-1]==1
    for i in reversed(range(len(quot))):
        quot[i]=a.pop()
        for j,v in enumerate(b[:-1]):
            a[i+j]-=v*quot[i]
    return quot,a


def phi(q):
    p=[-1]+[0]*(q-1)+[1]
    for j in range(1,q):
        if q%j==0:
            p,r=divide(p,phi(j))
            assert not any(r)
    return p


def charpoly(M):
    """Coefficients of det(x I - M), descending, via Newton identities."""
    n=len(M)
    assert all(len(row)==n for row in M)
    cols=list(zip(*M))
    P=M
    traces=[]
    coeff=[1]
    for j in range(1,n+1):
        traces.append(sum(P[i][i] for i in range(n)))
        z=-sum(u*v for u,v in zip(reversed(coeff),traces))
        assert z%j==0
        coeff.append(z//j)
        if j<n:
            P=[[sum(a*b for a,b in zip(row,col)) for col in cols] for row in P]
    return coeff


def compare(M,roots):
    """Pad with zero eigenvalues on the output side, preserving multiplicity."""
    n=len(M)
    assert n>=len(roots)
    p=[1]
    for value in roots:
        assert value>0
        p=[a-b*value for a,b in zip(p+[0],[0]+p)]
    assert charpoly(M)==p+[0]*(n-len(roots))


def predicted(q,k,r):
    """Unscaled coefficient from the formula under test, including q!."""
    val=Fraction(factorial(q)*q*comb(q,r-1)*((q+1)*k-(r-1)*(q-r+1)),
                 k*(q-k)*comb(q,k))
    assert val.denominator==1
    return int(val)


class Cyclotomic:
    """Pack nonnegative cyclic coefficient vectors as wide base-B integers."""
    def __init__(self,q,num):
        self.q=q
        self.poly=phi(q)
        # A column sums at most 2^q paths. For row products the total
        # coefficient mass is at most num * 4^q. No base-B carries occur.
        self.B=1 << (num*4**q).bit_length()
        self.M=self.B**q-1
        self.phase=[self.B**j for j in range(q)]

    def digits(self,v):
        v%=self.M
        a=[]
        for j in range(self.q):
            v,x=divmod(v,self.B)
            a.append(x)
        assert not v
        return a

    def star(self,v):
        return sum(a*self.phase[-j] for j,a in enumerate(self.digits(v)))

    def reduce(self,v):
        return divide(self.digits(v),self.poly)[1]

    def rational(self,v):
        a=self.reduce(v)
        assert not any(a[1:])
        return a[0]


def six_state(count,inputs,rows,adj,weights):
    """Apply each coefficient of the full Fock acceptance matrix to psi."""
    assert count==(3,3)
    # Larger packing base for products with signed state coefficients.
    R=Cyclotomic(5,10**8)
    def convert(x):
        return sum(a*z for a,z in zip(SMALL.digits(x),R.phase))
    SMALL=Cyclotomic(5,len(inputs))
    u=[]
    for word in inputs:
        i,j=[j for j,label in enumerate(word[1:]) if label==word[0]]
        sign=1 if word[0]==1 else -1
        # Adding twice the sum of all fifth roots keeps digits nonnegative.
        v=[2]*5
        for m,a in [(i+j,2),(3*i-j,-1),(3*j-i,-1)]:
            v[m%5]+=sign*a
        u.append(sum(a*z for a,z in zip(v,R.phase)))
    assert R.rational(sum(x*R.star(x) for x in u))==150
    # Each weighted two-step path has total coefficient mass at most
    # 20 * 10 * 4^5 * 6!, safely below the new base.
    assert len(u)*10*4**5*factorial(6)<R.B
    for conjugate in [False,True]:
        v=list(map(R.star,u)) if conjugate else u
        for k in range(6):
            args=[]
            for a in rows:
                if 5-sum(a)!=k:
                    continue
                amp=sum(convert(x)*y for x,y in zip(rows[a],v))%R.M
                args.append((a,weights[a]*amp))
            for j,y in enumerate(v):
                z=sum(convert(adj[a][j])*amp for a,amp in args)
                want=600*y if k==2 and not conjugate else 0
                assert R.reduce(z)==R.reduce(want)
    print('six-site 3V vector has norm squared 150, eigenvalue 600 t^2; conjugate killed')


def sector(q,count):
    """Direct output amplitudes at t=1, retaining the k exponent by row."""
    n=q+1
    inputs=list(words(count))
    assert len(inputs)*prod(map(factorial,count))==factorial(n)
    R=Cyclotomic(q,len(inputs))
    # A row a records how many photons of each label leave by mode 1.
    rows={a:[0]*len(inputs) for a in product(*(range(c+1) for c in count))
          if sum(a)<=q}
    for j,word in enumerate(inputs):
        # Pole (word[0]) always goes to mode 0.
        v={(0,)*len(count):1}
        for i,color in enumerate(word[1:]):
            new=v.copy()
            for a,amp in v.items():
                b=list(a)
                b[color]+=1
                b=tuple(b)
                new[b]=(new.get(b,0)+amp*R.phase[i])%R.M
            v=new
        for a,amp in v.items():
            rows[a][j]=amp
    adj={a:[R.star(x) for x in row] for a,row in rows.items()}
    weights={a:prod(factorial(z)*factorial(c-z) for z,c in zip(a,count))
             for a in rows}
    if q==5 and count==(3,3):
        six_state(count,inputs,rows,adj,weights)
    B={}
    # Verify every pair, including zeros between different frequency blocks.
    for a,b in combinations(list(rows)+[None],2):
        if b is None:
            b=a
        c=R.rational(sum(x*y for x,y in zip(rows[a],adj[b])))
        assert (sum(a)-sum(b))%q==0 or c==0
        B[a,b]=B[b,a]=c
    mult=Counter(sum(a) for a in rows)
    f=factorial(q)
    for k in range(1,q):
        group=[a for a in rows if sum(a)==q-k]
        M=[[weights[a]*B[a,b] for b in group] for a in group]
        roots=[]
        for r in range(1,min(k+1,q-k)+1):
            copies=mult[r]-mult[r-1]
            assert copies>=0
            roots.extend([predicted(q,k,r)]*copies)
        compare(M,roots)
    group=[a for a in rows if sum(a)%q==0]
    for T in (0,1):
        M=[[weights[a]*B[a,b]*(T if not any(a) else 1) for b in group]
           for a in group]
        compare(M,[f*(1+n*T)]+[f]*(len(count)-1))
    return len(inputs),len(rows)


def main():
    total=0
    for q in range(2,11):
        n=q+1
        # All multiplicities through n=6, up to three labels through n=8,
        # all two-label sectors through n=11.
        cap=n if n<=6 else 3 if n<=8 else 2
        pairs=[sector(q,c) for c in partitions(n,n) if len(c)<=cap]
        total+=len(pairs)
        print('PASS n',n,'label cap',cap,'sectors',len(pairs),
              'input words',sum(x for x,y in pairs),'output rows',sum(y for x,y in pairs))
    print('PASS exact Fock spectra for',total,'internal occupation sectors')
    for q in range(5,20):
        def peak_power(k,r):
            # q-th power of the maximum of a t^k / (1 + (q+1) t^q).
            a=Fraction(predicted(q,k,r),factorial(q))
            return (a*Fraction(q-k,q))**q*Fraction(k,(q+1)*(q-k))**k
        j=(q-1)//2
        low=peak_power(j,j+1)
        high=max(peak_power(k,r) for k in range(j+1,q)
                 for r in range(1,min(k+1,q-k)+1))
        assert low>high
        assert peak_power(2,3)>peak_power(1,2)>1
        if q==5:
            assert low==3
            assert max(peak_power(k,r) for k in range(1,q)
                       for r in range(1,min(2,q-k)+1))==Fraction(4,3)
        print('PASS q',q,'low endpoint',j,'beats every higher k')
    print('PASS finite exceptions for the exclusion of two V photons')


if __name__=='__main__':
    main()
