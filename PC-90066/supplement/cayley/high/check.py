"""Check GPU work assignments, output counts, terminal affine decisions and the source tables."""
import gzip
from pathlib import Path
import json,math,collections,subprocess
from generate import high
data=high()
lines=Path('high.txt').read_text().splitlines()
assert lines[0]=='Control 112 3 1 90 21 1 30 81 1 2 -3 1 -10 9'
assert len(lines)==len(data)+1
families=json.load(open('families.json'))
for line,(name,A,f,labels) in zip(lines[1:],data):
    assert line==' '.join(map(str,[name,sum(f),len(f),*f,*sum(A,[])]))
    assert labels==families[name]
    assert all(abs(y)<=x for row in A for x,y in zip(A[0],row))
results=[]
for i in range(8):
    hits=collections.Counter()
    with gzip.open('hits%d.txt.gz'%i,'rt') as src:
        for ln in src:
            name,m,s,score=ln.split()
            hits[name,int(s)>0]+=1
    rows=Path('pass%d.log'%i).read_text().splitlines()
    assert rows[0]=='Control 112 3 4 1 0 0' and hits.pop(('Control',True))==1
    assert len(rows)==1+len(data[i::8])
    for idx,line in zip(range(i,len(data),8),rows[1:]):
        nm,n,r,size,u,v,seed=line.split()
        n,r,size,u,v,seed=map(int,[n,r,size,u,v,seed])
        name,A,f,labels=data[idx]
        assert name==nm and sum(f)==n and len(f)==r and seed==((idx+1)<<32)
        assert size==1<<(r-1 if r<=32 else 22)
        assert hits.pop((nm,True),0)==u and hits.pop((nm,False),0)==v and max(u,v)<=300000
        results.append((n,r,size,len(labels),u,v))
    assert not hits
for full in [True,False]:
    subset=[s for s in results if (s[1]<=32)==full]
    print('exhaustive' if full else 'sampled',len(subset),'tables',sum(s[3] for s in subset),'group types',sum(s[2] for s in subset),'mask trials',sum(s[4]+s[5] for s in subset),'LP checks')
    if not full:print('orders in sample',sorted({s[0] for s in subset}))
assert not Path('unresolved.txt').read_text()
assert Path('lp.log').read_text().split()==[str(sum(s[4]+s[5] for s in results)),'checked','0','unresolved','8','controls',str(sum(s[4] for s in results)),'positive','shifts']
print('PASS')
