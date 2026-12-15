"""Independent arithmetic audit of the AME local lemmas and complementary boxes."""
from fractions import Fraction as R
from itertools import product, combinations, combinations_with_replacement
from math import comb as C

def check(ok,data):
    if not ok:
        raise AssertionError(data)

def mass(k, counts, target, name, fn):
    total=0
    for word in product(range(4),repeat=len(counts)):
        hits=[int(x<n) for x,n in zip(word,counts)]
        v=fn(hits)
        check(v>=int(all(hits)),(name,word,hits,v))
        total+=v
    actual=R(512,4**(k+len(counts)))*total
    check(actual==target,(name,actual,target))
    print(f"{name} = {actual}")

mass(1,[2]*7,8,'seven binary',lambda h:R(sum(h)*(sum(h)-3)*(sum(h)-4),84))
mass(0,[2]*8,R(64,5),'eight binary',lambda h:R(5-4*sum(h)+3*C(sum(h),2)-2*C(sum(h),3)+C(sum(h),4),15))
mass(0,[2]*7+[3],R(208,15),'seven binary and one ternary',
     lambda h:R(sum(C(sum(h[:7]),i)*(u+v*h[7]) for i,(u,v) in enumerate([(30,-20),(-24,14),(18,-8),(-12,3),(6,0)])),45))
mass(1,[2]*5,R(32,3),'five binary',lambda h:R(sum(h)-2*C(sum(h),2)+3*C(sum(h),3),15))
mass(2,[2]*6,4,'six binary',lambda h:R((sum(h)-2)*(sum(h)-3),12))
mass(2,[3]*4,12,'four ternary',lambda h:R((sum(h)-2)*(sum(h)-3),2))
mass(2,[3]*6,10,'six ternary',lambda h:R((sum(h)-3)*(sum(h)-4),6))
mass(2,[2]+[3]*5,8,'one binary five ternary',lambda h:R((sum(h)-3)*(sum(h)-4),6))
three=0
for word in product(range(4),repeat=8):
    i=word[:3].count(0)
    k=sum(x<2 for x in word[3:])
    num=C(i,2)*(3-2*k+C(k,2))+C(i,3)*(6*k-9)
    check(num>=30*int(i==3 and k==5),'three-fixed binary')
    three+=num
check(R(512*three,30*4**8)==R(16,5),'three-fixed binary integral')
print("three-fixed binary = 16/5")

def graph(r,n,h,e,w):
    if r==3:
        return h-C(h,2)+C(h,3)-n+C(n,2)+(2-n)*e+w
    if r==4:
        return 12*h-12*C(h,2)+5*C(h,3)-5*n-4*n*h+4*n*C(h,2)+6*C(n,2)-3*C(n,3)
    return -10+6*C(h,2)+6*n-2*n*C(h,2)-3*C(n,2)+C(n,3)+e-w+10*(n==0)

# Use just counts of vertices of degree 0, 1 and 2. This checks an outer
# relaxation of the labelled graph test and includes nongraphical cases.
for r in (3,4,5):
    q=7-r
    cases=0
    for n in range(r+1):
        for n2 in range(n+1):
            for n1 in range(n-n2+1):
                n0=n-n1-n2
                if n1%2:continue
                if (n2 and n<3) or (n1 and n<2):continue
                e=n2+n1//2
                if 2*n-e>6:continue
                for h in range(q+1):
                    if any(count and not(2<=h+d<=3) for d,count in enumerate([n0,n1,n2])):continue
                    value=graph(r,n,h,e,n2)
                    check(value>=0,(r,n,h,n0,n1,n2,e,value))
                    cases+=1
    # Build one allowed graph model by using the cycle of permutations i->i.
    # Each compatible pair of hits is all unequal symbols of {0,1,2}.
    # Only the actual pair and wedge counts affect the polynomial integral.
    full=0
    for word in product(range(4),repeat=7):
        n=sum(x<3 for x in word[:r]);h=sum(x<2 for x in word[r:])
        degree=[sum(x!=y and y<3 for y in word[:r]) for x in word[:r] if x<3]
        e=sum(degree)//2
        w=sum(C(x,2) for x in degree)
        full+=graph(r,n,h,e,w)-(10 if r==5 and n==0 else 0)
    full=R(full*128,4**7)+(10 if r==5 else 0)
    inside=12*graph(r,r,q,C(r,2),r*C(r-1,2))
    check((full,inside)=={3:(20,24),4:(104,108),5:(-298,-288)}[r],(r,full,inside))
    print(f"r={r}: {cases} relaxed degree profiles, inside {inside}, full upper {full}")
roots1={k for k in range(8) if k*(k-3)*(k-4)==0}
roots2={k for k in range(7) if (k-2)*(k-3)==0}
check(roots1=={0,3,4} and roots2=={2,3},'roots')
check(all((7-k in {0,3,4,7}) for k in roots1|{7}),'complement saturation')
for m in (9,10):
    for S in range(30,6*m+1):
        if S*S<=m*(S+60):
            check((m,S)==(10,30),'Cauchy equality')
check(3*8-3*4+1>R(64,5),'global binary cap')
print("PASS saturation roots, Cauchy equality and final union contradiction")
