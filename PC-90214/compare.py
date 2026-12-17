"""Compare independent values of each polynomial, not just final gcds."""
from diagonal import array
from array_check import polynomials
from word import F
import sys
for j in range(1,int(sys.argv[1])+1):
    p,table=polynomials(j)
    for w in ['', 'o','oo','a','b','aa','ea','eb','eaa']:
        a=array(j,w)
        if j<=5 and F(j,tuple({'o':-1,'e':-2,'a':1,'b':2}[k] for k in w))!=a:
            raise ValueError(('word',j,w))
        if p(w.translate(str.maketrans('oab','jfg')))!=a:
            raise ValueError(('columns',j,w))
    table.cache_clear()
    print('steps',j,'nine polynomials PASS',flush=True)
