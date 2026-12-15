"""Independent integer reconstruction of the low-rank orbit spectra."""
from audit import root,load
from math import prod,gcd
from functools import cache
from itertools import product
from collections import Counter
import json,gzip

@cache
def units(q):return tuple(i for i in range(1,q+1) if gcd(i,q)==1)
@cache
def ramanujan(q,k):
    h=q//gcd(q,k)
    mu=1
    a=h
    for j in range(2,h+1):
        if a%j:continue
        a//=j
        if not a%j:return 0
        mu=-mu
    return mu*len(units(q))//len(units(h))

def factors(n,lead=1):
    if n==1:yield ();return
    for d in range(2,n+1):
        if d%lead==0 and n%d==0:
            for tail in factors(n//d,d):yield (d,)+tail

def abelian():
    tabs=load(root/'schemes.txt');del tabs['Control']
    data={x[0]:x[3:] for x in json.load(open(root/'tables.json'))}
    assert tabs.keys()==data.keys()
    groups=full=records=0
    for n in range(2,109):
        for g in factors(n):
            groups+=1
            label='x'.join(map(str,g))
            X=list(product(*(range(m) for m in g)))
            orbits=[min(tuple(a*b%c for b,c in zip(x,g)) for a in units(n)) for x in X]
            reps=sorted(set(orbits));ix={x:j for j,x in enumerate(reps)}
            parts=[ix[x] for x in orbits]
            assert ('Full_'+label in tabs)==(len(reps)<=18)
            full+=len(reps)<=18
            C=[]
            for x in X:
                row=[]
                for y in reps:
                    m=n//gcd(n,*(b*(n//d) for b,d in zip(y,g)))
                    k=sum(a*b*(n//d) for a,b,d in zip(x,y,g))*m
                    assert k%n==0
                    row.append(ramanujan(m,k//n))
                C.append(row)
            for key,(part,gens) in data.items():
                if key.split('_')[-1]!=label:continue
                records+=1
                nn,r,f,A=tabs[key];assert nn==n and len(part)==len(reps)
                if not gens:assert part==list(range(r))
                graph=[set() for _ in reps]
                for M in gens:
                    assert all(g[i]*a%g[j]==0 for i,row in enumerate(M) for j,a in enumerate(row))
                    def image(x):return tuple(sum(a*b for a,b in zip(x,col))%d for col,d in zip(zip(*M),g))
                    assert len(set(map(image,X)))==n
                    lookup={x:k for x,k in zip(X,parts)}
                    for i,x in enumerate(reps):
                        j=lookup[image(x)]
                        graph[i].add(j);graph[j].add(i)
                unseen=set(range(len(reps)))
                while unseen:
                    stack=[min(unseen)];orbit=set(stack)
                    while stack:
                        more=graph[stack.pop()]-orbit
                        orbit|=more;stack.extend(more)
                    first=min(orbit)
                    assert orbit=={i for i,t in enumerate(part) if t==part[first]}
                    unseen-=orbit
                hist=Counter()
                for row in C:
                    vals=[0]*r
                    for j,x in zip(part,row):vals[j]+=x
                    hist[tuple(vals)]+=1
                assert hist==dict(zip(map(tuple,A),f))
    assert (groups,full,records)==(199,161,867)
    print('Abelian exact character tables',groups,full,records,flush=True)

def products(B,tab):
    n,r,f,A=tab
    idx=[B[0].index(k) for k in range(r)]
    assert A[0]==[B[0].count(k) for k in range(r)]
    constants=[]
    for j,x in enumerate(idx):
        counts=Counter((B[0][i],B[i][x]) for i in range(n))
        constants.append(counts)
    for row in A:
        got=[[0]*r for _ in range(r)]
        for x,counts in zip(row,constants):
            for (a,b),c in counts.items():got[a][b]+=c*x
        assert got==[[v*w for v in row] for w in row]
    return constants

def nonabelian():
    folder=root/'normal';tabs=load(folder/'schemes.txt');del tabs['Control']
    aliases=json.load(open(folder/'aliases.json')); assert set(aliases)==set(tabs)
    owner={k:name for name,ks in aliases.items() for k in ks}
    assert len(owner)==sum(map(len,aliases.values()))==655
    seen=set()
    for line,(name,A,f) in zip(gzip.open(folder/'groups.txt.gz','rt'),json.load(open(folder/'all.json')),strict=True):
        ns,j,raw=line.split(' ',2);n=int(ns);R=range(n)
        assert name=='Full_'+ns+'-'+j and name not in seen
        seen.add(name)
        elems=[x-1 for x in json.loads(raw)]
        M=[elems[i:i+n] for i in range(0,n*n,n)]
        assert M[0]==list(R)==[row[0] for row in M]
        assert all(sorted(row)==list(R) for row in M)
        assert all(sorted(row)==list(R) for row in zip(*M))
        assert any(M[i][j]!=M[j][i] for i in R for j in R)
        # Check associativity with every new left generator. Once left
        # translations L_a,L_b commute with all right translations, so does
        # L_ab = L_a L_b. Close the generated submonoid by left multiplication.
        seen_el={0};generators=[]
        for a in R:
            if a in seen_el:continue
            assert all(M[M[a][b]]==[M[a][t] for t in M[b]] for b in R)
            generators.append(a)
            todo=list(seen_el)
            while todo:
                x=todo.pop()
                for g in generators:
                    z=M[g][x]
                    if z not in seen_el:seen_el.add(z);todo.append(z)
        assert len(seen_el)==n
        inv=[row.index(0) for row in M]
        def orbit(g):
            powers=[];x=0
            for _ in R:
                powers.append(x);x=M[x][g]
            assert x==0
            return {M[M[h][a]][inv[h]] for a in {powers[z] for z in units(n)} for h in R}
        ids=[None]*n;rank=0
        for g in R:
            if ids[g]!=None: continue
            for y in orbit(g):
                assert ids[y]==None
                ids[y]=rank
            rank+=1
        assert rank==len(f) and ((rank<=18)==(name in owner))
        if rank<=18:
            tab=tabs[owner[name]]
            assert tab==(n,rank,f,A)
            products([[ids[M[inv[i]][j]] for j in R] for i in R],tab)
    assert len(seen)==918 and set(owner)<=seen
    print('Nonabelian group laws, class counts, alias coverage, product checks',len(seen),len(owner),len(tabs),flush=True)

def primitive():
    folder=root/'primitive'; tabs=load(folder/'schemes.txt'); del tabs['Control']
    tested=set();total=0
    for line in (folder/'perm.txt').read_text().splitlines():
        ns,j,p=line.split(' ',2); n=int(ns);key='P'+ns+'-'+j;total+=1
        if key not in tabs:continue
        tested.add(key)
        gens=[[v-1 for v in g] for g in json.loads(p)]
        assert all(sorted(g)==list(range(n)) for g in gens)
        B=[[-1]*n for _ in range(n)]
        rank=0
        for x in range(n):
            if B[0][x]>=0:continue
            stack=[(0,x)]
            while stack:
                a,b=stack.pop()
                if B[a][b]>=0:continue
                B[a][b]=B[b][a]=rank
                stack.extend((g[a],g[b]) for g in gens)
            rank+=1
        assert all(min(row)>=0 for row in B)
        assert all(B[i][i]==0 for i in range(n)) and rank==tabs[key][1]
        constants=products(B,tabs[key])
        for x in range(n):
            assert Counter((B[0][i],B[i][x]) for i in range(n))==constants[B[0][x]]
    assert tested==set(tabs) and len(tabs)==347 and total==999
    print('Primitive unordered actions and exact products',total,len(tabs),flush=True)

if __name__=='__main__':abelian();nonabelian();primitive()
