"""Select distinct spectral tables of abelian group orbit schemes."""
import numpy as np,json,sys,random
from math import gcd,prod
from collections import Counter
from build import groups,power_data,label,table
def merge(part,p):
    parent=list(part)
    def root(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for i,j in enumerate(p):
        a,b=root(i),root(j)
        parent[max(a,b)]=min(a,b)
    return [root(i) for i in range(len(part))]
def key(A,f):
    # Deduplication heuristic only. The selected partitions are explicitly stored.
    return tuple(sorted((m,tuple(sorted(zip(A[0],row)))) for m,row in zip(f,A)))
def generate():
    yield 'Control',[[1,30,81],[1,2,-3],[1,-10,9]],[1,90,21]
    for name,A,f,part,gens in json.load(open('tables.json')):yield name,A,f
def gen():
    rng=random.Random(90066)
    data=[]
    for g in groups():
        X,base,first,lab,C=power_data(g)
        n=len(X);l=len(g);r=len(first)
        if r<=18:
            A,f=table(C,list(range(r)))
            data.append(['Full_'+label(g),A,f,list(range(r)),[]])
        if r<=9:continue
        sizes=np.array(g)
        scale=np.array([[b//gcd(a,b) for b in g] for a in g])
        seen=set();cnt=Counter()
        pool=[]
        for attempt in range(440):
            T=np.array([[rng.randrange(gcd(a,b)) for b in g] for a in g])*scale
            pix=(X@T%sizes)@base
            if len(set(pix))!=n:continue
            perm=lab[pix[first]]
            assert len(set(perm))==r
            pool.append((T.tolist(),perm))
        for j in range(len(pool)+min(240,len(pool)*4)):
            part=list(range(r));gens=[]
            for step in range(3):
                M,p=pool[j] if step==0 and j<len(pool) else rng.choice(pool)
                gens.append(M);part=merge(part,p)
                rank=len(set(part))
                if rank<=16:break
            if not 4<=rank<=16 or rank==r or cnt[rank]>=(3 if rank>=15 else 6):continue
            ix={a:i for i,a in enumerate(sorted(set(part)))}
            part=[ix[x] for x in part]
            A,f=table(C,part)
            sig=key(A,f)
            if sig in seen:continue
            seen.add(sig);cnt[rank]+=1
            data.append([f'Aut{rank}-{cnt[rank]}_'+label(g),A,f,part,gens])
    data.sort(key=lambda x:-len(x[2]))
    json.dump(data,open('tables.json','w'),separators=(',',':'))
    print('tables',len(data),'groups',len({x[0].split('_')[1] for x in data}),Counter(len(x[2]) for x in data),file=sys.stderr)
    print('absent',[g for g in groups() if label(g) not in {x[0].split('_')[1] for x in data}],file=sys.stderr)
if __name__=='__main__':
    gen()
    for name,A,f in generate():print(name,sum(f),len(f),*f,*sum(A,[]))
