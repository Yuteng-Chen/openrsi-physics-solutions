"""Independent small tests for the proof bridge. python-flint, no numerical ranks."""
import sys
sys.path.insert(0,'src')
from algebra import BITS,valid,expand,words
from itertools import product
from collections import Counter
from certificate import W,obs,P,T,split
from flint import fmpz_mat

def entries(w,left,right):
    # Literal tensor entries between fixed letters. Common spectators can
    # occur only at I, and both index strings must be independent.
    d={}
    for s in product([0,1],repeat=w.count('I')):
        b=iter(s)
        codes=[BITS[t] if t!='I' else 3*next(b) for t in w]
        padded=[BITS[left]]+codes+[BITS[right]]
        if any(x&y for x,y in zip(padded,padded[1:])):continue
        row=sum((c&1)<<i for i,c in enumerate(codes))
        col=sum((c>>1)<<i for i,c in enumerate(codes))
        d[row,col>>1]=1
    return d
def check(m):
    n=m+2
    for w in map(''.join,product(BITS,repeat=m+1)):
        if not valid('D'+w+'U'):continue
        # Test both the constant and linear coefficient separately.
        src=entries(w,'D','U')
        terms=[(w+'I',-1)]
        if w.endswith('I'):terms.append((w[:-1]+'XI',1))
        diff=Counter(src)
        for u,s in terms:
            if valid('D'+u+'D'):
                for k in entries(u,'D','D'):diff[k]+=s
        if any(diff.values()):raise ValueError(('spectators',w))
        if entries(w+'U','D','D')!={(a+(1<<(m+1)),b):1 for a,b in src}:raise ValueError(w)
    # Test the fixed D map against unrestricted word expansion.
    count=0
    for p in map(''.join,product(BITS,repeat=n)):
        if not valid('D'+p+'D'):continue
        count+=1
        d=Counter()
        for t,s in expand('D'+p+'D'):
            if t.startswith('ID') and t.endswith('DI'):
                for key in entries(t[2:-2],'D','D'):d[key]+=s
        for a,b in entries(p,'D','D'):
            for x in W(n):
                if a&~x:continue
                for y in W(m):
                    if not y&~b:d[x,y]-=(-1)**((x^a).bit_count())
        if any(d.values()):raise ValueError(('B0',p))
    if count!=len(W(m))*len(W(n)):raise ValueError('dimension')
    print('interior PASS',m,count)
def full_test(m):
    # Form H and K column by column directly by disjointness, then use
    # exact integer powers on the full path space, with no prefix reduction.
    w=W(m); b=1<<(m-1)
    results=[]
    for t in (-2,1,2):
        h=[];k=[]
        for y in w:
            def entry(x):
                return t**y.bit_count() if not x&y and not x&(x>>1) else 0
            h.append([entry(x)+t*entry(x+b) for x in W(m-1)])
            k.append([entry((x>>2)+b) if not x&1 else 0 for x in w])
        H=fmpz_mat(h).transpose(); K=fmpz_mat(k).transpose()
        v=[P(i%7-3) for i in range(len(w))]
        X=fmpz_mat([[int(c(0))] for c in v])
        test=H*X;test2=H*K*X
        if [int(c(t)) for c in obs(m,v,2)]!=test.entries()+test2.entries():raise ValueError('obs')
        rows=H.tolist()
        for _ in range(8):
            if fmpz_mat(rows).rank()==len(w):break
            H=H*K;rows+=H.tolist()
        else:raise ValueError((m,t))
        results.append(len(rows)//H.nrows())
    print('full integer test PASS',m,'steps at -2,1,2',results,flush=True)
if __name__=='__main__':
    for m in range(1,6):check(m)
    for m in range(4,11):full_test(m)
