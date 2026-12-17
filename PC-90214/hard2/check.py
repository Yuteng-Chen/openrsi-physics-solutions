from algebra import *
import json
from collections import Counter
for r in range(5,9):
 def vec(word):
  d=Counter()
  for w,s in expand(word):
   u=w.strip('I')
   if len(u)==r+1 and u.startswith('UD') and u[-2:] in ['IU','IX']: d[u[2:-2]]+=s*(1 if u[-1]=='U' else -1)
  return d
 for w in words(r):
  if len(w)==r and w[0]==w[-1]=='D':continue
  d=vec(w)
  if len(w)==r and w[0]=='D' and w[-2:] in ['IU','DU']:
   p=w[1:-2]
   if w.endswith('DU'):
    d.subtract(vec('D'+p+'IU'))
    if p.endswith('I') and valid('D'+p[:-1]+'XIU'):d.update(vec('D'+p[:-1]+'XIU'))
   else:continue
  assert not any(d.values()),(w,d)
 print('checked',r)
for r in range(5,9):
 def vec2(word):
  d=Counter()
  for w,s in expand(word):
   u=w.strip('I')
   if len(u)==r+1 and u.startswith('UD') and u[-2:] in ['DU','IX'] and u[-3] in 'IU': d[u[2:-2]]+=s*(1 if u[-2:]=='DU' else -1)
  return d
 for w in words(r):
  if len(w)==r and w[0]==w[-1]=='D':continue
  d=vec2(w)
  if len(w)==r and w[0]=='D' and w[-2:] in ['IX','DU']:
   p=w[1:-2]
   if w.endswith('DU'):
    d.update(vec2('D'+p+'IX'))
    if p.endswith('I') and valid('D'+p[:-1]+'XIX'):d.subtract(vec2('D'+p[:-1]+'XIX'))
   else:continue
  assert not any(d.values()),(w,d)
 print('checked2',r)
