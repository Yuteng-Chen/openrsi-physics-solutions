"""Independent archive audit. No imports from the inspected package."""
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt, prod
import json,sys
if not __debug__: raise RuntimeError("Assertions required")
root=Path(sys.argv[1])
scale=10**26

def solve(rows):
    # Primitive integer row operations followed by rational substitution.
    a=[[*row,-1] for row in rows]
    k=len(a)
    for c in range(k):
        ix=[i for i in range(c,k) if a[i][c]]
        if not ix:return None
        t=min(ix,key=lambda i:abs(a[i][c]))
        a[c],a[t]=a[t],a[c]
        for j in range(c+1,k):
            if not a[j][c]: continue
            b=a[j][c]; d=a[c][c];g=gcd(b,d)
            b//=g;d//=g
            tail=[d*x-b*y for x,y in zip(a[j][c+1:],a[c][c+1:])]
            z=gcd(*tail) or 1
            a[j][c:]=[0]+[e//z for e in tail]
    x=[Q(0)]*k
    for c in reversed(range(k)):
        x[c]=(Q(a[c][-1])-sum(b*y for b,y in zip(a[c][c+1:-1],x[c+1:])))/a[c][c]
    return x

def vertices(tab,m):
    n,r,f,A=tab
    sel=[j+1 for j in range(r-1) if m>>j&1]
    cols=[tuple(row[j] for j in sel) for row in A]
    theta=Q(-1); lower=[]; upper=[]; tally=Counter()
    for J in combinations(range(r),len(sel)):
        tally['tries']+=1
        x=solve([cols[i] for i in J])
        if x is None:continue
        tally['sol']+=1
        y=[1+sum(a*b for a,b in zip(row,x)) for row in cols]
        assert all(y[i]==0 for i in J) and sum(a*b for a,b in zip(y,f))==n
        if min(y)>=0:
            theta=max(theta,y[0]);tally['psd']+=1
        else:
            s=sum(fi*isqrt(abs(z.numerator)*scale**2//z.denominator) for z,fi in zip(y,f))
            lower.append(Q(s*s,n*scale**2));upper.append(Q((s+n)**2,n*scale**2))
    assert theta>=1
    return theta,min(lower,default=None),min(upper,default=None),tally

def load(file):
    tabs={}
    for line in file.read_text().splitlines():
        name,*parts=line.split();n,r,*v=map(int,parts)
        f=v[:r];A=[v[h:h+r] for h in range(r,len(v),r)]
        assert name not in tabs and len(A)==r and len(A[-1])==r
        assert sum(f)==n and f[0]==1 and min(f)>0 and all(row[0]==1 for row in A)
        assert max(map(abs,sum(A,[])))<=112 and sum(A[0])==n and min(A[0])>0
        for i in range(r):
            for j in range(i+1):
                assert sum(c*row[i]*row[j] for c,row in zip(f,A))==n*A[0][i]*(i==j)
        tabs[name]=(n,r,f,A)
    return tabs

def replay(tabs):
    control=vertices(tabs['Control'],1);assert control[2]<28==vertices(tabs['Control'],2)[0]
    del tabs['Control']
    return control

def audit(folder):
    tabs=load(folder/'schemes.txt');replay(tabs)
    total=Counter()
    for worker in range(8):
        logs=(folder/f'scan{worker}.tsv').read_text().splitlines()
        assert [z.split()[0] for z in logs]==['Control']+list(tabs)[worker::8]
        assert logs[0].split()[7:9]==['0','1'] and int(logs[0].split()[10])==1 and float(logs[0].split()[9])<0
        failures={}
        for raw in (folder/f'scan{worker}.err').read_text().splitlines():
            tok=raw.split()
            if tok[0]!='FLAG' or tok[1]=='Control':continue
            key=tok[1];m=int(tok[3]);n,r,*_=tabs[key];full=(1<<(r-1))-1
            for x,num in zip((m,full^m),map(int,tok[5].split('/'))):
                assert 0<=x<=full and failures.setdefault(key,{}).setdefault(x,num)==num
        for line in logs[1:]:
            name,*parts=line.split()
            n,r,m,tries,sol,psd,num,hits=map(int,parts[:8])
            gap=float(parts[8]);arg,wide=map(int,parts[9:])
            assert (n,r)==tabs[name][:2] and 2<=r<=18 and m==2**(r-1)
            assert tries==sum(comb(r,k)*comb(r-1,k) for k in range(r))
            assert 0<psd<=sol<=tries-num and 0<=num<=wide<=tries and gap>0
            flag=failures.get(name,{})
            assert hits==len(flag) and num==sum(flag.values())
            total.update(tables=1,masks=m,tries=tries,refused=num,flags=hits)
            if not flag and r>5:continue
            idx=flag if flag else range(m)
            test={i:vertices(tabs[name],i) for i in idx}
            tally=sum((row[3] for row in test.values()),Counter())
            if flag: total['repair_tries']+=tally['tries']
            else:
                assert tally['sol']==sol and tally['psd']==psd and tally['tries']==tries
                total['small_tables']+=1;total['small_tries']+=tries
            for i,(th,lo,up,_) in test.items():
                assert lo is None or lo>test[m-1-i][0]
    print(folder.name,dict(total),flush=True)
    return tabs,total

if __name__=='__main__':
    assert (root/"scan.cu").read_bytes()==(root/"normal/scan.cu").read_bytes()==(root/"primitive/scan.cu").read_bytes()
    totals=Counter();alltabs=[]
    for f in (root,root/'normal',root/'primitive'):
        tables,t=audit(f)
        totals+=t;alltabs.append(tables)
    assert totals['tries']==247521475107 and totals['refused']==223 and totals['flags']==30 and totals['repair_tries']==2299
    print('PASS',dict(totals),flush=True)
