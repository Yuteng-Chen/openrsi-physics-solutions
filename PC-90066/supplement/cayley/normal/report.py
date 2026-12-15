"""Verify work coverage and independently re-solve the closest cases in Python."""
import sys,itertools,math,collections,hashlib,json
from fractions import Fraction as Q
from pathlib import Path
import make,search,resolve
if not __debug__:raise RuntimeError('Assertions must be enabled')
def exact(name,A,f,mask):
    r=len(f);n=sum(f)
    def vertices(bits):
        cols=[i+1 for i in range(r-1) if (bits>>i)&1]
        mat=[[row[i] for i in cols] for row in A]
        for rows in itertools.combinations(range(r),len(cols)):
            sol=search.solve([mat[i] for i in rows])
            if sol is None:continue
            d,x=sol
            y=[d+sum(a*b for a,b in zip(row,x)) for row in mat]
            assert all(y[i]==0 for i in rows) and sum(a*b for a,b in zip(f,y))==n*d
            yield d,y,x
    theta=max(Q(y[0],d) for d,y,x in vertices((1<<(r-1))-1-mask) if min(y)>=0)
    S=10**22;low=None;high=None;cnt=0
    for d,y,x in vertices(mask):
        if min(y)>=0:continue
        cnt+=1
        s=sum(a*math.isqrt(abs(b)*S*S) for a,b in zip(f,y))
        lower=Q(s*s,n*d*S*S)
        upper=Q((s+n)**2,n*d*S*S)
        low=lower if low is None else min(low,lower)
        high=upper if high is None else min(high,upper)
    assert cnt and (low>theta if name!='Control' else high<theta)
    return theta,low-theta,high-theta,cnt
def main():
    logical=list(make.generate());ref={x[0]:x for x in logical}
    assert len(logical)==len(ref)
    found={};rows=[];replayed=0;refused=0;flagged=0
    for i in range(8):
        lines=Path(f'scan{i}.tsv').read_text().splitlines()
        assert [s.split()[0] for s in lines]==['Control']+[l for l,A,f in logical[1+i::8]]
        for line in lines:
            label,*fields=line.split()
            n,r,m,tries,sol,psd,fail,hits=map(int,fields[:8])
            gap=float(fields[8]);mask,wide=map(int,fields[9:])
            _,A,f=ref[label]
            assert len(f)==r and sum(f)==n and 2**(r-1)==m
            assert tries==math.comb(2*r-1,r) and 0<psd<=sol<=tries and wide<=tries
            if label=='Control':
                assert not fail and hits==1 and mask==1 and -0.814<gap<-.813
            else:
                assert gap>0 and label not in found
                if fail or hits:
                    replayed+=resolve.repair(label,A,f,fail,hits,gap)
                    refused+=fail;flagged+=hits
                found[label]=True
                rows.append((r,m,tries,sol,psd,wide,gap,mask,label))
    assert set(found)==set(ref)-{'Control'}
    def show(tag,sub):
        print(tag,'schemes',len(sub),'masks',sum(x[1] for x in sub),'bases',sum(x[2] for x in sub),'nonsingular',sum(x[3] for x in sub),'psd',sum(x[4] for x in sub),'wide',sum(x[5] for x in sub))
    show('TOTAL',rows);show('Full',[x for x in rows if x[-1].startswith('Full_')]);show('Others',[x for x in rows if not x[-1].startswith('Full_')])
    for r in sorted({x[0] for x in rows}):
        subset=[x for x in rows if x[0]==r]
        show(r,subset)
    def check(label,m,gap):
        theta,lo,hi,n=exact(*ref[label],m)
        assert float(lo)-1e-10<gap<float(hi)+1e-10
        print('CPU',label,'mask',m,'theta',str(theta),'indefinite bases',n,'cost minus theta',format(float(lo),'.12g'),flush=True)
    check('Control',1,(math.sqrt(14)+21*math.sqrt(6))**2/112-28)
    for r in sorted({x[0] for x in rows}):
        g,m,l=min((g,m,l) for a,_,_,_,_,_,g,m,l in rows if a==r)
        if m!=-1:check(l,m,g)
    print('GPU refusals',refused,'rechecked masks',flagged,'replayed bases',replayed)
    print('PASS: 8 positive controls and exhaustive mask counts, no unresolved comparisons.')
if __name__=='__main__': main()
