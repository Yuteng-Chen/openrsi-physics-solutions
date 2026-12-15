"""Replay every flagged mask plus its complement with unbounded integers."""
import itertools,math
from fractions import Fraction as Q
from pathlib import Path
import search
def replay(name,A,f,mask):
    r=len(f);n=sum(f)
    cols=[j+1 for j in range(r-1) if mask>>j&1]
    rows=[[a[i] for i in cols] for a in A]
    upper=Q(-1);lower=None
    S=10**22
    count=psd=sol=0
    for idx in itertools.combinations(range(r),len(cols)):
        count+=1
        z=search.solve([rows[i] for i in idx])
        if z is None:continue
        sol+=1
        d,x=z
        assert d>0
        y=[d+sum(a*b for a,b in zip(row,x)) for row in rows]
        assert all(not y[i] for i in idx) and sum(a*b for a,b in zip(f,y))==n*d
        if min(y)>=0:
            upper=max(upper,Q(y[0],d));psd+=1
        else:
            s=sum(a*math.isqrt(abs(b)*S*S) for a,b in zip(f,y))
            value=Q(s*s,n*d*S*S)
            lower=value if lower is None else min(lower,value)
    assert upper>=1 and count==math.comb(r,len(cols))
    return upper,lower,count,sol,psd
def repair(name,A,f,num,flags,gap):
    full=2**(len(f)-1)-1
    masks=set()
    for i in range(8):
        for line in Path('scan%d.err'%i).read_text().splitlines():
            v=line.split()
            if v[:2]==['FLAG',name]:
                m=int(v[3])
                masks.update((m,full-m))
    assert len(masks)==flags and num>0
    results={m:replay(name,A,f,m) for m in sorted(masks)}
    for m,(u,v,c,ns,np) in results.items():
        theta=results[full-m][0]
        assert v is None or (v>theta and float(v-theta)>=gap-1.e-8)
        print('Resolved',name,m,'bases',c,'theta',theta,'indefinite lower',None if v is None else float(v),flush=True)
    return sum(x[2] for x in results.values())
