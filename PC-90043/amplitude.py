"""Construct 2 x 256 pure-screen rows in exact Gaussian-rational arithmetic."""

from functools import cache
from itertools import combinations
from math import prod

from sympy import QQ_I as C

from tensors import einstein, fixture

I = C(0, 1)
ZERO = C(0)


def conj(z):
    return C(z.x, -z.y)


def coefficients(f):
    _, _, _, dirs, weights = fixture(f)
    z = [C(a, b) for a, b in dirs]

    @cache
    def part(mask, lengths):
        if not lengths:
            return C(int(mask == 0))
        if mask.bit_count() != sum(lengths):
            return ZERO
        ans = ZERO
        for ar in combinations((j for j in range(8) if (mask >> j) & 1), lengths[0]):
            t = prod(z[a] - z[b] for a, b in combinations(ar, 2))
            term = t**4 / 3 if len(ar) == 2 else t**2
            ans += term * part(mask ^ sum(1 << j for j in ar), lengths[1:])
        return ans

    factor = C(2 * prod(e * e for e in weights))

    def base(mask):
        plus = 255 ^ mask
        return [
            part(plus, (2, 2, 2, 2)),
            part(plus, (2, 3, 3)),
            part(plus, (2, 2, 2)) * conj(part(mask, (2,))),
            part(plus, (3, 3)) * conj(part(mask, (2,))),
            part(plus, (2, 3)) * conj(part(mask, (3,))),
        ]

    out = []
    for mask in range(256):
        cs = []
        for m, b in zip(base(mask), base(255 ^ mask)):
            cs += [factor * (m + conj(b)), factor * I * (m - conj(b))]
        cs.append(factor * part(255 ^ mask, (2, 2)) * conj(part(mask, (2, 2))))
        out.append(cs)
    assert all(x == conj(y) for a, b in zip(out, out[::-1]) for x, y in zip(a, b))
    return out


def determinant(rows):
    a = [list(r) for r in rows]
    d = C(1)
    for i in range(len(a)):
        p = next(j for j in range(i, len(a)) if a[j][i])
        if i != p:
            d = -d
            a[i], a[p] = a[p], a[i]
        d *= a[i][i]
        for j in range(i + 1, len(a)):
            c = a[j][i] / a[i][i]
            for k in range(i + 1, len(a)):
                a[j][k] -= c * a[i][k]
    return d


def check_mhv(eh, f, removed=(0, 1, 2)):
    _, _, _, dirs, w = fixture(f)
    z = [C(x, y) for x, y in dirs]

    def angle(i, j):
        return conj(z[i] - z[j])

    # Hodges formula, with the little-group convention fixed in the proposal.
    h = [
        [
            ZERO if i == j else C(4 * w[i] * w[j]) * (z[i] - z[j]) / angle(i, j)
            for j in range(8)
        ]
        for i in range(8)
    ]
    for i in range(8):
        h[i][i] = -sum(h[i], ZERO)
    a, b, c = removed
    keep = [i for i in range(8) if i not in removed]
    det = determinant([[h[i][j] for j in keep] for i in keep])
    base = det / (
        64
        * (angle(a, b) * angle(b, c) * angle(c, a)) ** 2
        * C(prod((2 * e) ** 2 for e in w))
    )
    for i, j in combinations(range(8), 2):
        exact = base * angle(i, j) ** 8 * C((4 * w[i] * w[j]) ** 4)
        idx = (1 << i) | (1 << j)
        assert eh[idx] == exact and eh[255 ^ idx] == conj(exact)


def all_amplitudes(f):
    e = [C(x, y) for x, y in einstein(f)]
    check_mhv(e, f)
    return [[a, *b] for a, b in zip(e, coefficients(f))]
