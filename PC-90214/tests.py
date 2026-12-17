from newton import *
from random import Random
rng=Random(90214)
for n in range(1,11):
    a=[P([rng.randint(-5,5),rng.randint(-5,5)]) for p in paths(n)]
    t=compat(n,a)
    for p,r in zip(paths(n),t):
        if r!=sum(u*x**y.count('1') for y,u in zip(paths(n),a) if not int(p,2)&int(y,2)):raise ValueError('compat')
    if n>=4:
        T=dict(zip(paths(n),t))
        H={p:T[p+'0']+x*T.get(p+'1',zero) for p in paths(n-1)}
        k=len(paths(n-2)); h=len(paths(n-3)); t0=len(paths(n-1))
        f=F(n,a)
        if [H[p+'0'] for p in paths(n-2)]!=compat(n-2,f[:k]):raise ValueError('F1')
        u=[f[j]+(x*f[j+h] if j+h<k else zero)-x*f[k+j] for j in range(h)]
        if [H[p+'01'] for p in paths(n-3)]!=compat(n-3,u):raise ValueError('F2')
        K=[zero if p[0]=='1' else T[p[2:]+'01'] for p in paths(n)]
        if [s+x*v for s,v in zip(S(n-2,f[:k]),[-z for z in S(n-2,a[t0:])])]!=[(1+x)*c for c in K]:raise ValueError('K')
    print('symbolic transfer test',n,flush=True)
