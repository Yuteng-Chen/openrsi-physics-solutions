"""Exact anchored optical certificate. Python 3.9+, standard library only."""
from itertools import combinations, permutations
from math import comb

SITES = tuple(range(5))
KNOTS = ((0,1), (1,2), (2,3), (3,4), (1,1), (1,0))
UNITS = ((1,0), (0,1), (-1,0), (0,-1))


def require(ok):
    if not ok:
        raise ArithmeticError('certificate failed')


def weight(sites, q):
    """Return the Gaussian integer coefficients of prod_i H[i, q(i)]."""
    pol = [(1, 0)]
    for i, j in enumerate(q):
        s, t = sites[i], sites[j]
        if s and t:
            a, b = UNITS[(t-s) % 4]
            res = [(0, 0)]
            for x, y in pol:
                u, v = res[-1]
                res[-1] = u + a*x - b*y, v + a*y + b*x
                res.append((x,y))
            pol = res
        elif not s and t:
            # The two pole/ring transitions jointly contribute t.
            pol.insert(0, (0,0))
    return pol


def slack(sites, words, gap):
    """Realification of (per H - gap*t^4)I minus the chosen word block."""
    words = sorted(words)
    idx = {word: k for k, word in enumerate(words)}
    d, n = len(words), len(sites)
    C = [[[0]*(2*d) for _ in range(2*d)] for _ in range(5)]
    per = [[0,0] for _ in range(5)]
    for q in permutations(range(n)):
        pol = weight(sites, q)
        for k, (r,s) in enumerate(pol):
            per[k][0] += r
            per[k][1] += s
        for j, word in enumerate(words):
            i = idx.get(tuple(word[x] for x in q))
            if i is None:
                continue
            for k, (r,s) in enumerate(pol):
                A = C[k]
                A[i][j] -= r
                A[i+d][j+d] -= r
                A[i][j+d] += s
                A[i+d][j] -= s
    require(all(s == 0 for r,s in per))
    if sites == SITES:
        require([r for r,s in per] == [24,0,0,0,120])
    for k,A in enumerate(C):
        for i in range(2*d):
            A[i][i] += per[k][0] - (gap if k == 4 else 0)
        require(A == list(map(list,zip(*A))))
    return C


def psd(A):
    """Fraction-free elimination with explicit checks at zero pivots."""
    n, prev, rank = len(A), 1, 0
    for k in range(n):
        p = A[k][k]
        require(p >= 0)
        if p == 0:
            require(not any(A[k][k:]))
            continue
        for i in range(k+1,n):
            for j in range(i,n):
                x, rem = divmod(p*A[i][j]-A[k][i]*A[k][j],prev)
                require(rem == 0)
                A[i][j] = x
        prev, rank = p, rank + 1
    return rank


def certify(C):
    """PSD coefficients after homogeneous interval substitutions."""
    n = len(C[0])
    ranks = []
    for (a,b),(c,d) in zip(KNOTS,KNOTS[1:]):
        for j in range(5):
            # [x^j] (a+cx)^k (b+dx)^(4-k)
            w = [sum(comb(k,l)*comb(4-k,j-l)*a**(k-l)*c**l
                     * b**(4-k-j+l)*d**(j-l)
                     for l in range(max(0,j+k-4),min(k,j)+1))
                 for k in range(5)]
            B = [[sum(v*C[k][i][h] for k,v in enumerate(w))
                  for h in range(n)] for i in range(n)]
            ranks.append(psd(B))
    return min(ranks),max(ranks)


def main():
    count = 0
    for p in (0,1):
        for m in range(1,5):
            words = {w for w in permutations((0,)*m + tuple(range(1,6-m)))
                     if w[p] == 0}
            C = slack(SITES,words,8)
            lo,hi = certify(C)
            print('anchor',p,'multiplicity',m,'dimension',len(words),
                  'real coefficient ranks',lo,hi)
            count += 1
    for k in range(1,5):
        for sites in combinations(SITES,k):
            C = slack(sites,permutations(range(k)),0)
            certify(C)
            count += 1
        print('proper principal submatrices of size',k,'checked',comb(5,k))
    print('PASS',count,'blocks,',count*5*(len(KNOTS)-1),'exact PSD tests')


if __name__ == '__main__':
    main()
