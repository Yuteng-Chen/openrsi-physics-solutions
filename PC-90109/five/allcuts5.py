"""Integer certificate of the PPT-mixture bound. Requires verify5.py."""
from itertools import combinations, permutations, product
from math import comb
from verify5 import SITES, weight, psd, require

DEN = 64
GAP = 3
# Lists of Gaussian integer columns, with the final entry suppressed.
DATA = {(0,): [[[(-1, 0), (0, 0), (0, 0), (-1, -1), (0, 0), (0, 0), (0, 0), (0, 0), (0, 0), (0, 0), (0, 0)],
         [(1, 0), (1, 1), (-1, 0), (0, -1), (1, 0), (0, 0), (0, 0), (1, 0), (-1, 0), (-1, 0), (1, 0)],
         [(-2, 0), (0, 0), (-2, -1), (1, 0), (1, 0), (1, 1), (1, 0), (1, 0), (2, 1), (-2, 1), (0, 0)],
         [(2, 0), (-3, 2), (0, -1), (-1, 0), (1, -1), (2, 0), (2, -1), (1, -1), (-2, 1), (0, 1), (-5, 1)],
         [(-2, 0), (1, 3), (0, 0), (2, 0), (5, 2), (-3, -2), (1, 3), (-1, -5), (1, -2), (0, -1), (-2, -1)],
         [(5, 0), (-5, -2), (-2, -1), (-5, 0), (4, 3), (-2, -1), (2, 0), (-5, 0), (4, 2), (2, 1), (5, 0)],
         [(3, 0), (-6, 0), (1, -1), (4, -7), (3, -4), (-7, 9), (-12, 2), (6, -1), (8, 0), (1, -1), (-3, 6)],
         [(-1, 0), (-9, 6), (23, -2), (3, -3), (3, -5), (1, -5), (-4, -3), (-5, -1), (-4, 0), (-17, 16), (10, -3)]]],
 (0, 1): [[[(9, 0), (-2, 1), (3, -8), (-1, 6), (-4, 3)]],
          [[(6, 0), (2, 1), (-1, -1), (-1, -1), (4, 3)],
           [(4, 0), (-5, 6), (-1, 6), (3, -6), (-1, -6)],
           [(-13, 0), (9, 7), (-7, 6), (3, -8), (10, 5)]]],
 (1,): [[[(0, 0), (0, 0), (0, 0), (0, 0), (1, 0), (-1, 0), (1, 0), (0, 1), (-1, 0), (0, 0), (0, 1)],
         [(2, 0), (0, 0), (0, -1), (1, 1), (0, 1), (1, -1), (-2, 0), (-1, 1), (-2, 0), (1, -1), (1, 0)],
         [(-2, 0), (3, 1), (-1, -1), (2, 0), (1, 0), (-3, 0), (-1, 0), (-1, 0), (2, 0), (0, 0), (3, 0)],
         [(3, 0), (-1, -2), (-1, 2), (-4, 0), (6, 1), (-1, 0), (4, 0), (-7, -3), (1, 2), (1, -1), (1, 1)],
         [(6, 0), (-5, 11), (-4, -11), (-2, -3), (3, 0), (-4, 1), (4, 3), (3, 2), (2, -5), (0, 6), (3, -5)],
         [(-9, 0), (6, 4), (6, -7), (-1, 2), (-2, -4), (7, 2), (10, 12), (-7, 0), (-11, -3), (-6, -6), (3, 3)]]],
 (1, 2): [[[(9, 0), (7, -4), (2, -4), (-5, 6), (-1, -1)]],
          [[(6, 0), (-7, 0), (-4, 1), (5, -1), (5, 0)],
           [(5, 0), (1, 3), (-1, -4), (-10, -2), (6, 5)],
           [(-6, 0), (8, 5), (-11, -6), (7, -4), (3, 3)]]],
 (1, 3): [[[(3, 0), (-1, 3), (1, 1), (1, -3), (-3, 0)]],
          [[(7, 0), (0, 0), (0, 0), (-3, 3), (7, 0)],
           [(3, 0), (-7, 3), (-6, 3), (7, -6), (2, 1)],
           [(-12, 0), (6, 9), (-7, -10), (1, 0), (12, 0)]]]}

PAIRS = tuple(combinations(SITES, 2))
PERMS = tuple(permutations(SITES))
CUTS = ((0,), (1,), (0,1), (1,2), (1,3))
ENDS = ((0,1), (2,5), (1,2), (2,3), (4,5), (1,0))


def image(q):
    """Sparse signed permutation matrices on the ten two-subsets."""
    sign = (-1)**sum(a>b for a,b in combinations(q,2))
    for i,(a,b) in enumerate(PAIRS):
        j = PAIRS.index(tuple(sorted((q[a],q[b]))))
        yield i,j,(1,sign,1 if q[a]<q[b] else -1)


def verify_faithful():
    """Independence of the 120 images modulo 101 implies complex independence."""
    pivots = {}
    for q in PERMS:
        row = [0]*300
        for i,j,signs in image(q):
            for h,s in enumerate(signs):
                row[100*h + 10*i + j] = s % 101
        for k,x in enumerate(row):
            if not x:
                continue
            if k not in pivots:
                inv = pow(x,-1,101)
                pivots[k] = [(inv*y)%101 for y in row]
                break
            for i in range(k,300):
                row[i] = (row[i] - x*pivots[k][i])%101
    require(len(pivots) == 120)
    print("rank of permutation images modulo 101",len(pivots))


def diagram(A,kind,j,k):
    """Permutation after partial transpose on A of T_j T_k^*."""
    B = tuple(x for x in SITES if x not in A)
    q = [None]*5
    if len(A) == 1:
        labels = tuple(permutations(B))[::2]
        J,K = labels[j],labels[k]
        q[A[0]],q[J[0]] = K[0],A[0]
        for u,v in zip(J[1:],K[1:]):
            q[u] = v
    elif kind == 1:
        labels = tuple(product(A,B))
        a,r = labels[j]
        b,s = labels[k]
        q[r],q[b] = a,s
        q[next(x for x in A if x!=b)] = next(x for x in A if x!=a)
        for u,v in zip((x for x in B if x!=r),(x for x in B if x!=s)):
            q[u] = v
    else:
        labels = tuple(permutations(B))
        J,K = labels[j],labels[k]
        q[A[0]],q[A[1]] = K[:2]
        q[J[0]],q[J[1]],q[J[2]] = A[0],A[1],K[2]
    require(sorted(q) == list(SITES))
    return tuple(q)


def correction(A,mats):
    """Integer coefficients of transposed sums, times DEN^2."""
    coeff = {q:[0,0] for q in PERMS}
    require(len(mats) == len(A))
    for kind,X in enumerate(mats,1):
        for col in X:
            require(len(col) == (11 if len(A)==1 else 5))
            vec = list(col) + [(-sum(x for x,y in col),-sum(y for x,y in col))]
            for j,(a,b) in enumerate(vec):
                for k,(c,d) in enumerate(vec):
                    z = coeff[diagram(A,kind,j,k)]
                    z[0] += a*c+b*d
                    z[1] += b*c-a*d
    return coeff


def check(C,left,right):
    a,b = left
    c,d = right
    ranks = []
    for j in range(5):
        w = [sum(comb(k,l)*comb(4-k,j-l)*a**(k-l)*c**l*b**(4-k-j+l)*d**(j-l)
                 for l in range(max(0,j+k-4),min(k,j)+1)) for k in range(5)]
        p = 24*w[0]+120*w[4]
        R = [[[0]*20 for _ in range(20)] for _ in range(3)]
        for q in PERMS:
            val = weight(SITES,q)
            u,v = C[q] if C else (0,0)
            re = (int(q == SITES)*p - sum(z*x for z,(x,y) in zip(w,val)))*DEN**2 - p*u
            im = -sum(z*y for z,(x,y) in zip(w,val))*DEN**2 - p*v
            # Subtract GAP * t^4 (I - P_sym) and clear the factor 120.
            re = 120*re - GAP*w[4]*(120*int(q==SITES)-1)*DEN**2
            im = 120*im
            for r,s,signs in image(q):
                for B,sign in zip(R,signs):
                    B[r][s] += sign*re
                    B[r+10][s+10] += sign*re
                    B[r][s+10] -= sign*im
                    B[r+10][s] += sign*im
        for B in R:
            require(B == list(map(list,zip(*B))))
            ranks.append(psd(B))
    return min(ranks),max(ranks)


def verify_optical_vector():
    """Eq. (28) in lexicographic order of horizontal triples.

    The complementary vertical pairs have reverse lexicographic order.
    The vector omits its common normalization factor 1/sqrt(42).
    """
    v = [(3,0),(0,1),(-3,0),(-3,0),(0,-1),(3,0),(0,-1),(0,1),(0,-1),(0,1)][::-1]
    require(sum(x*x+y*y for x,y in v) == 42)
    out = [[[0,0] for _ in v] for _ in range(5)]
    for q in PERMS:
        for k,(a,b) in enumerate(weight(SITES,q)):
            for i,j,_ in image(q):
                x,y = v[j]
                out[k][i][0] += a*x-b*y
                out[k][i][1] += a*y+b*x
    for k,row in enumerate(out):
        for u,(x,y) in zip(row,v):
            require(u == ([112*x,112*y] if k==2 else [0,0]))
    require(23*112*2**2*3**2 == 24*(24*3**4+120*2**4))
    print("optical vector verified, eigenvalue 112*t^2, ratio 24/23 at t=2/3")



def main():
    verify_faithful()
    verify_optical_vector()
    print("left tail",check(None,*ENDS[:2]))
    print("right tail",check(None,*ENDS[-2:]))
    for A in CUTS:
        C = correction(A,DATA[A])
        for left,right in zip(ENDS[1:-2],ENDS[2:-1]):
            print("cut",A,left,right,check(C,left,right))
    print("PASS 255 exact PSD tests")


if __name__ == '__main__':
    main()
