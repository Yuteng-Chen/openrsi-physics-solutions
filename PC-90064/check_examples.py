"""Small independent arithmetic checks of the examples and sector inequalities.

The proof in proof.md is analytic. These finite tests are only diagnostics.
"""
from fractions import Fraction as F
from itertools import product


def check_zero_cost(d):
    # e^(-b Delta) = e^(-c Delta) = 1/2. Use coordinates (copy, label).
    states = list(product(range(2), range(d)))

    def transition(x, y):
        block = F(1, d) if x[0] == y[0] == 0 else int(x == y)
        return F(1, 4 * d) + F(1, 4) * (block + int(x == y))

    for x in states:
        assert sum(transition(x, y) for y in states) == 1
        assert all(0 < transition(x, y) == transition(y, x) for y in states)
    for a in range(d):
        p = [sum(transition((i, a), (j, a)) for j in range(2)) for i in range(2)]
        assert p[1] - p[0] == F(d - 1, 4 * d)
        # Gram determinant for the two features 1 and next-label probability.
        determinant = (p[0]**2 + p[1]**2) / 2 - ((p[0] + p[1]) / 2)**2
        assert determinant == F((d - 1)**2, 64 * d**2) > 0
    print("Exact rank-two Gram minors for", d, "active labels")


def check_sector_identity():
    count = passed = 0
    for p, q in product([F(1, 5), F(1, 2), F(2, 3), F(1)], repeat=2):
        for a, b, c, d in product(range(-2, 3), repeat=4):
            count += 1
            good = True
            for s, t in product((-1, 1), repeat=2):
                forward = p*a + s*p*q*b + t*c + s*t*q*d
                reverse = q*a + s*b + t*p*q*c + s*t*p*d
                assert forward + reverse == (p+q)*(a+s*t*d) + (1+p*q)*(s*b+t*c)
                good &= min(forward, reverse) >= 0
            if good:
                passed += 1
                assert all(a+s*b+t*c+s*t*d >= 0 for s,t in product((-1, 1), repeat=2))
    print("Bidirectional sector maps", passed, "out of", count, "tested matrices")


def check_cycle():
    # On the sign column and its cyclic shift, 6 Delta Q / pi has
    # diagonal -6 and off-diagonal entries 4 and -4.
    f = [1, 1, -1, -1]
    h = f[1:] + f[:1]
    for j in range(4):
        assert 5*f[(j+1)%4] + f[j-1] - 6*f[j] == -6*f[j]+4*h[j]
        assert 5*h[(j+1)%4] + h[j-1] - 6*h[j] == -6*h[j]-4*f[j]
        assert f[j] == f[(1-j)%4]
    assert sum(x*y for x,y in zip(f,h)) == 0
    print("Four-cycle generator action and reflection symmetry verified")


def rank(matrix):
    rows = [list(map(F, row)) for row in matrix]
    pivot = 0
    for j in range(len(rows[0])):
        index = next((i for i in range(pivot, len(rows)) if rows[i][j]), None)
        if index is None:
            continue
        rows[pivot], rows[index] = rows[index], rows[pivot]
        for i in range(pivot+1, len(rows)):
            scale = rows[i][j] / rows[pivot][j]
            rows[i] = [x - scale*y for x,y in zip(rows[i],rows[pivot])]
        pivot += 1
    return pivot


def check_incoming(sizes):
    labels = [a for a, size in enumerate(sizes) for _ in range(size)]
    N = len(labels)
    Q = [[(i+1)*(j+1) if labels[i] != labels[j] else 0
          for j in range(N)] for i in range(N)]
    for i in range(N):
        Q[i][i] = -sum(Q[i])
    for a, n in enumerate(sizes):
        inside = [i for i in range(N) if labels[i] == a]
        outside = [i for i in range(N) if labels[i] != a]
        incoming = [[Q[i][j] for j in outside] for i in inside]
        assert rank(incoming) == 1
        z = [sum(row) for row in incoming]
        assert all(z[h] == -Q[i][i] > 0 for h,i in enumerate(inside))
        # Theorem 3 factorization with v scaled to the all-ones vector.
        for h,i in enumerate(inside):
            for j in outside:
                assert Q[j][i] * sum(z) == z[h] * sum(Q[j][k] for k in inside)
        powers = [[Q[i][i]**k for k in range(n)] for i in inside]
        assert rank(powers) == n
    print("Incoming rank, generator factorization and Krylov ranks verified for", sizes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    for size in (2, 3, 5, 11):
        check_zero_cost(size)
    check_sector_identity()
    check_cycle()
    check_incoming((1, 2, 3, 5, 8, 13))
