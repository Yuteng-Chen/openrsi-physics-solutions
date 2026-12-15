"""Independent finite checks of the stronger 556 argument. Standard library."""
from fractions import Fraction as Q
from itertools import product, combinations, permutations
from math import comb as C

def check(truth,detail):
    if not truth:raise AssertionError(detail)

def asymmetric():
    a=b=0
    for x,y in product(range(4),range(5)):
        p=x*(6-3*y+C(y,2))+C(x,2)*(2*y-6)+3*C(x,3)
        check(p>=9*(x==3 and y==4),'mixed majorant')
        a+=p*C(3,x)*C(4,y)*3**y
    check(Q(128*a,9*2**3*4**4)==Q(40,3),'first cap')
    for i,y in product(range(4),range(6)):
        p=C(i,2)*(6-3*y+C(y,2))+C(i,3)*(6*y-15)
        check(p>=18*(i==3 and y==5),'triple majorant')
        b+=p*C(3,i)*3**(3-i)*C(5,y)*3**y
    check(Q(512*b,18*4**8)==Q(16,3),'second cap')
    def J(p,b):return C(b,2)+(1-b)*p*(2-p)
    total=sum(J(p,b)*C(5,p)*3**(5-p)*C(2,b) for p,b in product(range(6),range(3)))
    check(Q(128*total,4**5*2**2)==32,'J total')
    check(2*J(5,2)==32 and all(J(i,j)>=0 for i,j in product(range(3),repeat=2)),'J on support')
    check([i for i in range(3) if not J(i,2)]==[1],'J restricted')
    # Enumerate all light-cell choices. A light symbol's partner profile has
    # two entries of weight 2 and one zero, independently on either axis.
    patterns=set()
    for h in range(6,11):
        for l1,l2 in product(set(permutations([0,2,2])),repeat=2):
            third=[size-x-y for size,x,y in zip((4,4,h),l1,l2)]
            if sorted(third[:2]) not in ([0,0],[0,2],[2,2]):continue
            if not 0<=third[2]<=Q(16,3):continue
            patterns.add((h,third[2]))
    check(patterns=={(h,h-4) for h in range(6,10)}|{(6,4),(7,5)},patterns)
    # Integer splits of the five-edge path into values on a third ternary
    # coordinate. At each internal vertex the sum must be a 2/2 split.
    splits=[v for v in product(range(3),repeat=3) if sum(v)==2]
    tally=0
    for paths in product(splits,repeat=5):
        vals=[tuple(x+y for x,y in zip(a,b)) for a,b in zip(paths,paths[1:])]
        if any(sorted(row)!=[0,2,2] for row in vals):continue
        if vals[0]==vals[2] or vals[1]==vals[3]:continue
        check(all(2 in row for row in paths),paths)
        tally+=1
    check(tally>0,'path cases')
    print('PASS 40/3 and 16/3 caps, J saturation, ternary table types and',tally,'path profiles')

def pair_counts():
    # Recover all possible ordered triple count tables directly from cross
    # marginals. In a distinct pair the 11, 10 and 01 cells have two each.
    triples={}
    for m in (8,9):
        rows=[]
        for vals in product(range(3),repeat=7):
            n=(m-sum(vals),*vals)
            if n[0]<0:continue
            good=True
            for pos in (1,2,4):
                for j in range(8):
                    if j&pos:continue
                    should=m-6 if j==0 else 2
                    if n[j]+n[j|pos]!=should:
                        good=False;break
                if not good:break
            if good:rows.append(n)
        triples[m]=rows
    check(all(len(v)==3 for v in triples.values()),triples)
    check(all(sum(x for j,x in enumerate(v) if j.bit_count()%2)==0 or
              v[7]>0 for v in triples[9]),'zero xor')
    check(next(v for v in triples[9] if v[7]==2)==(1,2,2,0,2,0,0,2),'odd case')
    check(next(v for v in triples[9] if v[7]==1)==(2,1,1,1,1,1,1,1),'full case')
    accepts=0
    for extra in combinations(range(1,8),3):
        cells=[[x for x in extra if x&pos] for pos in (1,2,4)]
        if not all(len(row)==2 for row in cells):continue
        check(any(len({x.bit_count()%2 for x in row})==1 for row in cells),extra)
        accepts+=1
    check(accepts==4,accepts)
    # Eight words. Enumerate all possible extra binary columns balanced
    # against the three independent bits and recover their affine support.
    accepts=0
    for support in combinations(range(8),4):
        if any(sum(bool(x&pos) for x in support)!=2 for pos in (1,2,4)):continue
        forms=[m for m in range(1,8) if len({(x&m).bit_count()%2 for x in support})==1]
        check(len(forms)==1 and forms[0].bit_count()>=2,support)
        accepts+=1
    check(accepts==8,accepts)
    print('PASS triple counts for 8 and 9 words, four possible minority extensions and eight affine columns')

def tensors(d):
    # Use ternary subset indicators in F_2^3 directly. Label the missing
    # symbol by first occurrence. No first-coordinate matching is fixed.
    match=[v for v in product(range(3),repeat=6)
           if all(v.count(t)==2 for t in range(3)) and v[0]==0 and v.index(1)<v.index(2)]
    check(len(match)==15,'perfect matchings')
    words=list(product(range(3),repeat=d))
    data={w:(sum(1<<i for i,v in enumerate(words) if all(x!=y for x,y in zip(v,w))),1<<j)
          for j,w in enumerate(words)}
    exceptional=tested=0
    changes=[(k&-k).bit_length()-1 for k in range(1,64)] # Gray code
    for m in product(match,repeat=d):
        acts=[data[w] for w in zip(*m)]
        actual=distinct=bits=0
        tested+=1
        for slot in changes:
            actual^=acts[slot][0]
            distinct^=acts[slot][1]
            bits^=1<<slot
            tested+=1
            if actual or not distinct:continue
            check(d==3 and bits==63,(m,bits))
            check(all(len(set(zip(a,b)))==6 for a,b in combinations(m,2)),m)
            exceptional+=1
    print(f'PASS {d} ambient ternary tensor factors, {tested} cases, {exceptional} unpaired zero sums')

def global_tables():
    # Each regular row is (4,4,6/7) up to permutation. A binary row has
    # two entries between six and eight, with total mass 14 or 15.
    def ok(row):
        v=sorted(row)
        return sum(v) in (14,15) and (v[:2]==[4,4] or (v[0]==0 and 6<=v[1]<=v[2]<=8))
    rows=[v for v in product([0,4,6,7,8],repeat=3) if ok(v)]
    tested=0
    for mat in product(rows,repeat=3):
        if sum(map(sum,mat))>43 or not all(ok(col) for col in zip(*mat)):continue
        nr=sum(row.count(4)>0 for row in mat)
        nc=sum(col.count(4)>0 for col in zip(*mat))
        check(nr==nc and nr in (0,3),mat)
        tested+=1
    check(tested>0,'matrix profiles')
    for types in range(2,5):
        for counts in product(range(1,7),repeat=types):
            if sum(counts)!=6:continue
            check(any(x+y>=4 for x,y in combinations(counts,2)),counts)
    print('PASS',tested,'ordered ternary-pair tables and six-site matching multiplicities')

if __name__=='__main__':
    asymmetric()
    pair_counts()
    tensors(3);tensors(4)
    global_tables()
