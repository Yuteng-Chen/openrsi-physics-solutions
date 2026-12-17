from algebra import *
from collections import Counter
if not __debug__:raise RuntimeError('enable assertions')
for r in range(5,10):
 for w in words(r):
  if len(w)==r and w[0]=='D' and w[-1] in 'DU':continue
  e=Counter()
  f=Counter()
  for u,c in expand(w):
   t=u.strip('I')
   if len(t)==r+1 and t.startswith('UD') and t[-2:] in ('IX','DU') and u[-1]!='I':
    e[t[2:-2],t[-2:]]+=c
   if len(t)==r+1 and t.startswith('UD') and t.endswith("DU"):
    assert u[-1]!='I'
   if len(t)==r and t[0] in 'XU' and t[-1] in 'XU' and t[1]==t[-2]=='I' and (len(w)<r or w[0]==w[-1]=='X'):
    f[t[1:-1]]+=c*(1 if t[0]==t[-1] else -1)
  assert not any(f.values()),w
  for (v,s),c in list(e.items()):
   if v[-1] in 'IU':assert e[v,'IX']==e[v,'DU']
   if v[-1]=='D':assert not e[v,'IX']
   if v[-1]=='X':assert e[v,'IX']==-e[v[:-1]+'I','IX']
 print('PASS',r)
