"""Integer check for the quantitative kernel compression bound."""
import json
from orbits import P,polar
import numpy as np,itertools,sys
A=np.array([[int(i!=j and not polar(x,y)) for j,y in enumerate(P)] for i,x in enumerate(P)])
D=json.load(open("cases.json"))
def det(M):
    if not len(M):return 1
    return sum((-1)**j*int(m)*det(np.delete(M[1:],j,axis=1)) for j,m in enumerate(M[0]))
def proj(d):
    K=(140*np.eye(112)+14*A-5).astype(np.int64)
    assert np.array_equal(K@K,168*K) and np.array_equal((2*np.eye(112)-A)@K,np.zeros_like(A))
    k=np.delete(np.arange(112),d);B=K[np.ix_(d,d)];C=K[np.ix_(k,d)]
    den=det(B)
    adj=np.array([[(-1)**(i+j)*det(np.delete(np.delete(B,j,0),i,1)) for j in range(4)] for i in range(4)],dtype=np.int64)
    assert np.array_equal(B@adj,den*np.eye(4,dtype=np.int64)) and den>0
    num=den*K[np.ix_(k,k)]-C@adj@C.T
    assert (abs(num)<=den*168).all() and np.trace(num)==den*168*86
    R=2**20
    return (num*R+den*84)//(den*168),np.where(np.triu(A[np.ix_(k,k)],1))
if __name__=='__main__':
    import torch as t
    card=int(sys.argv[1])
    t.cuda.set_device(card)
    t.set_default_dtype(t.float64)
    R=2**20
    for j in range(card,len(D),8):
        Q,(a,b)=proj(D[j])
        M=t.tensor(Q,device='cuda',dtype=t.float64)
        i=t.tensor(a,device='cuda');k=t.tensor(b,device='cuda')
        def sub(x,y):return M[x[:,None],y]
        plus=sub(i,i)*sub(k,k)
        cross=sub(i,k)*sub(k,i)
        def same(x,y):return (x[:,None]==y).double()
        inc=same(i,i)+same(k,k)-same(i,k)-same(k,i)
        I=t.eye(len(a),device='cuda')
        for label,H in [('real',plus+cross),('imag',plus-cross+inc*(R*R//32))]:
            v=t.linalg.eigvalsh(H)[0].item()/R**2
            # Choose a dyadic shift. Test rounded Cholesky on a separate matrix.
            h=int(v*1024)-4
            assert 0<h<1024 and len(a)<=1566
            L=t.round(t.linalg.cholesky(H-I*((h+2)*2**30)))
            assert L.abs().max()<=2**21 and 1566*2**42<2**53
            B=H-I*(h*2**30)-L@L.T
            assert B.abs().max()<2**38 and t.equal(B,B.T)
            slack=(2*B.diagonal()-B.abs().sum(dim=1)).min().item()
            assert slack>0
            print(j,label,len(a),v,h,int(slack),flush=True)
