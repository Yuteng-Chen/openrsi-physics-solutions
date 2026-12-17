from word import *
def array(j,w):
    N=sum(1+max(0,k) for k in w)
    forced=allowed=prev=0;i=0
    for k in w:
        if k==-2:forced|=1<<i
        if k>=0:
            prev|=((1<<k)-1)<<i
            allowed|=1<<(i+k)
            i+=k
        i+=1
    @cache
    def solve(t,u,v):
        if t==j:return P(1)
        mask=((1<<(N+t))-1)&~(u|(v<<1))
        extra=0
        if t==0:
            mask&=allowed
            extra=forced
        a=mask;out=P()
        while True:
            out+=x**(a|extra).bit_count()*solve(t+1,a|extra,u)
            if not a:return out
            a=(a-1)&mask
    y=x**prev.bit_count()*solve(0,prev,0);solve.cache_clear()
    return y
for j in range(1,8):
    X=() if j%2==0 else (-2,)
    def calc(w):
        p=array(j,w)
        if j<=5 and p!=F(j,w):raise ValueError(('words',j,w))
        return p
    a,b,c=[calc(X+q) for q in [(1,),(2,),(1,1)]]
    d=sum((k+1)//2 for k in range(1,j))+(j+1)//2*(j%2)
    poly=(2*x*x+4*x+1)*b*b+x*(x+2)**2*c*a
    if poly.leading_coefficient()!=1 or poly.degree()!=2*d+3*(j+1)+3:raise ValueError(j)
    print(j,'a,b,c',a.degree(),b.degree(),c.degree(),'monic',poly.degree(),flush=True)
