from flint import fmpq as Q, fmpq_mat as M
def prove(z):
    q=(1+z)**2/z**2
    s=(1+2*z)/z**2
    A=M([[1+z,q],[-z,z*(1-q)]])
    B=M([[0,0],[1,s]])
    C=M([[-1,q],[0,z*(1-q)]])
    D=A-C;E=A-B;J=C-E
    I=M([[1,0],[0,1]])
    f=D*C
    if D*f!=(z+2)*f or z*f*f!=-(2*z*z+4*z+1)*f:raise ValueError('F')
    if z**2*J*J!=(1-z)*(z*z+3*z+1)*J+(z+2)*(2*z+1)*I:raise ValueError('J')
    for j in range(5):
        n=A.nrows()
        D=A-C;E=A-B;J=C-E
        R=M([r+[e/z for e in d] for r,d in zip(C.tolist(),D.tolist())])
        S=M([r+[e/z for e in d] for r,d in zip(J.tolist(),D.tolist())])
        O=[[0]*(2*n) for i in range(n)]
        a=M(R.tolist()+O);b=M(O+R.tolist());c=M(S.tolist()+O)
        d=a-c;e=a-b;h=c-e
        for i in range(3):
            for k in range(1,4):
                v=(d**i)*c*h**(k-1)
                def first(M0):return M([r[:n] for r in M0.tolist()])
                t=z**k*(first(v*h)+first(v)*E)
                if t!=M((E**i*D**k*C).tolist()+[[0]*n for _ in range(n)]):raise ValueError('transition')
        A,B,C=a,b,c
    print('blocks pass',z)
for z in [Q(-2),Q(-1,2),Q(-3),Q(1),Q(2,3)]:prove(z)
