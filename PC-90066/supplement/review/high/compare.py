"""Compare independent CPU screen to archived hit multisets and review all counts."""
from pathlib import Path
import collections, gzip, sys
H=Path(sys.argv[1])/'high'
limit=int(sys.argv[2])
def record(line):
    k,m,s,a=line.split()
    return (k,int(m),int(s),int(a))
cpu=collections.Counter(record(z) for z in sys.stdin)
rank={};names=[]
for z in (H/'high.txt').read_text().splitlines():
    k,_,r,*_=z.split()
    rank[k]=int(r)
    names.append(k)
expected=collections.Counter()
tally=collections.Counter(); trials=0
for worker in range(8):
    counts=collections.Counter()
    with gzip.open(H/f'hits{worker}.txt.gz','rt') as f:
        for z in f:
            q=record(z)
            k,m,s,a=q
            counts[k,s>0]+=1
            if k=='Control' and worker:continue
            if rank[k]<=limit or rank[k]>32:expected[q]+=1
            if k!='Control':tally[rank[k]>32]+=1
    logs=(H/f'pass{worker}.log').read_text().splitlines()
    assert len(logs)==len(names[1+worker::8])+1
    for i,z in enumerate(logs):
        k,n,r,size,plus,minus,seed=z.split()
        idx=0 if not i else 1+worker+8*(i-1)
        assert names[idx]==k and int(seed)==idx<<32 and int(r)==rank[k]
        assert int(size)==1<<(rank[k]-1 if rank[k]<=32 else 22)
        assert int(plus)==counts.pop((k,True),0) and int(minus)==counts.pop((k,False),0)
        if k!='Control' and (rank[k]<=limit or rank[k]>32):trials+=int(size)
    assert not counts
assert expected==cpu
print('PASS all worker assignments, signs and recorded hit counts',dict(tally))
print('PASS exact hit multiset comparison at ranks 19 through',limit,'and all sampled ranks')
print('CPU mask trials excluding control',trials,'hits',sum(cpu.values())-1)
