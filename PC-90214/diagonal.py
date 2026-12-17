"""Integer polynomial transfer along diagonals of the array. Run with python-flint."""
from flint import fmpz_poly as P
from functools import cache
import time,sys
x=P([0,1])
@cache
def words(n):
    if not n:return [0]
    return sorted([2*m for m in words(n-1)]+[2*m+1 for m in words(n-1) if not (m&1)])
@cache
def pairs(n):
    w=words(n)
    loc={s:i for i,s in enumerate(w)}
    return [[(i,loc[s^b]) for i,s in enumerate(w) if s&b] for b in (1<<j for j in range(n))]
def sums(n,v):
    # result[y] = sum of input weights on words disjoint from y
    for bit in pairs(n):
        for i,k in bit:v[k]+=v[i]
    for i,m in enumerate(words(n)):
        if m.bit_count()%2:v[i]=-v[i]
    for bit in pairs(n):
        for i,k in bit:v[i]+=v[k]
    return v
def array(j,letters):
    # o = J, e = E, a = F_1, b = F_2
    s=''.join({'o':'0','e':'1','a':'Y*','b':'YY*'}[i] for i in letters)
    L=len(s)
    levels={}
    for t in range(-1,j):
        for i in range(1,L+max(t,0)+1):
            spec='*' if t>=1 else ('1' if s[i-1]=='Y' else '0') if t==-1 else s[i-1].replace('Y','0')
            levels.setdefault(t-2*i,{})[i]=spec
    if not levels:return P(1)
    last=0;prev={0:P(1)}
    for d in range(min(levels),max(levels)+1):
        row=levels.get(d,{})
        start=min(row,default=0);n=len(row)
        if set(row)!=set(range(start,start+n)):raise ValueError('interval')
        must=sum(1<<i for i,q in row.items() if q=='1')
        forbid=sum(1<<i for i,q in row.items() if q=='0')
        vals=[]
        for m in words(n):
            a=m<<start
            if a&forbid or a&must!=must:vals.append(P())
            else:vals.append(prev[a&last].left_shift(m.bit_count()))
        last=((1<<n)-1)<<start
        prev={m<<start:c for m,c in zip(words(n),sums(n,vals),strict=True)}
    return prev[0]
def check(j):
    p=lambda w:array(j,w)
    a,b,c=p('a'),p('b'),p('aa')
    u,v,w=a/x,b/(x*x),c/(x*x)
    pos=(2*x*x+4*x+1)*v*v+(x+2)**2*u*w
    unit=x*(x+2)*u*u*p('oo')+(x-1)*(x*x+3*x+1)*u*v*p('o')-x*(2*x+1)*v*v*p('')
    if j%2:a,b,c=p('ea'),p('eb'),p('eaa')
    monic=(2*x*x+4*x+1)*b*b+x*(x+2)**2*c*a
    if monic.leading_coefficient()!=1 or unit[0]!=-1 or pos[0]!=5:raise ValueError('coefficient')
    g=monic.gcd(unit).gcd(pos)
    count=0
    while g(-1)==0:
        g=g/(x+1)
        count+=1
    if g!=1:raise ValueError((j,g))
    return count
if __name__=='__main__':
    for j in range(5,int(sys.argv[1])+1):
        start=time.monotonic()
        count=check(j)
        print('j',j,'r',j+10,'gcd=(z+1)^',count,'PASS',round(time.monotonic()-start,3),flush=True)
