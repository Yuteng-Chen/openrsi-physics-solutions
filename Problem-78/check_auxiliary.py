#!/usr/bin/env python3
"""Additional exact box bounds used by the aligned-slice proof."""
from itertools import product
from math import comb as C
from fractions import Fraction as F

def check():
    # Directly sum over 4^8 words, including one-fixed and three-fixed tests.
    totals = [0,0,0,0]
    for w in product(range(4),repeat=8):
        x=sum(v<2 for v in w[1:4])
        y=sum(v<3 for v in w[4:])
        p=(x*(6-3*y+C(y,2))+C(x,2)*(-6+2*y)+3*C(x,3))*(w[0]==0)
        i=w[:3].count(0)
        z=sum(v<3 for v in w[3:])
        q=C(i,2)*(6-3*z+C(z,2))+C(i,3)*(-15+6*z)
        k=sum(v<3 for v in w[2:6])
        s=(k-2)*(k-3)*(w[:2]==(0,0))
        b=sum(v<2 for v in w[1:])
        t=b*(b-3)*(b-4)*(w[0]==0)
        targets=(9*(x==3 and y==4 and w[0]==0), 18*(i==3 and z==5),
                 2*(k==4 and w[:2]==(0,0)),84*(b==7 and w[0]==0))
        vals=(p,q,s,t)
        if any(v<a for v,a in zip(vals,targets)):
            raise ValueError((w,vals,targets))
        totals=[n+v for n,v in zip(totals,vals)]
    got=[F(v*512,d*4**8) for v,d in zip(totals,(9,18,2,84))]
    if got!=[F(40,3),F(16,3),F(12),F(8)]:
        raise ValueError(got)
    print(f"All 65,536 words passed. Caps: {', '.join(map(str,got))}")

if __name__=='__main__':
    check()
