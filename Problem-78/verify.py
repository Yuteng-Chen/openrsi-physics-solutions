#!/usr/bin/env python3
"""Exact checks for the Problem 78 support obstruction.

Python 3.9+, standard library. No network or code-loading from the material of
earlier contributors. With an optional argument, check the hash-pinned
JSON DATA published by Denis Titov in Physics Commons #1025.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import comb as C
from pathlib import Path
import sys

WITNESS_SHA256 = "75ca8adfff9fa8326b7eaace8e804674407956807ce4bacb3d406bd3e50405a9"

# Row i, column j multiplies binom(binary hits, i) binom(ternary hits, j).
# Each record is (denominator, rows of integer numerators, expected mass).
MIXED = {
    1: (45, [[30, -20], [-24, 14], [18, -8], [-12, 3], [6]], Q(208, 15)),
}


def require(test, msg):
    if not test:
        raise ValueError(msg)


def mixed_caps():
    """Evaluate every profile and sum by direct uniform multiplicities."""
    for t, (den, rows, cap) in MIXED.items():
        b = 8 - t
        require(den > 0 and all(i + len(row) - 1 <= 4 for i, row in enumerate(rows)), "degree")
        total = 0
        for x, y in product(range(b + 1), range(t + 1)):
            h = sum(c * C(x, i) * C(y, j)
                    for i, row in enumerate(rows) for j, c in enumerate(row))
            require(h >= den * (x == b and y == t), (t, x, y, h))
            total += C(b, x) * 2**b * C(t, y) * 3**y * h
        mass = Q(512 * total, 4**8 * den)
        require(mass == cap, (t, mass, cap))
        print(f"Mixed box ({b} binary, {t} ternary): cap {mass}")

    for b, cap in enumerate((Q(10), Q(8))):
        # Two fixed sites, b binary and 6-b ternary sites. The residual
        # quadratic numerator is (K-3)(K-4), with K the total hits.
        n = 6 - b
        total = 0
        for x, y in product(range(b + 1), range(n + 1)):
            k = x + y
            h = (k - 3) * (k - 4)
            require(h >= 6 * (k == 6), ("two fixed", b, k))
            total += C(b, x) * 2**b * C(n, y) * 3**y * h
        mass = Q(512 * total, 4**8 * 6)
        require(mass == cap, (b, mass, cap))
        print(f"Two fixed sites ({b} binary, {n} ternary): cap {mass}")


def prior_moments():
    """Direct uniform sums over 4^8 actual words, including the prior tests."""
    q = range(4)
    boxes = ((0, 8, (5, -4, 3, -2, 1), 15, Q(64, 5)),
             (0, 6, (1, -1, 1, -1, 1), 5, Q(96, 5)),
             (1, 7, (0, 3, -4, 3), 42, Q(8)),
             (2, 6, (3, -2, 1), 6, Q(4)))
    totals = Counter()
    for word in product(q, repeat=8):
        j = word.count(0)
        g = j * (j - 1) * (j - 3) * (j - 4)
        require(g >= 1120 * (j == 8), ("point", word))
        totals["point"] += g
        for d, endpoint in [(1, 210), (2, 150)]:
            i = word[d:].count(0)
            j, k = word[:d].count(0), word[:d].count(1)
            p = (1 - j - k) * (C(i, 2) - 3*C(i, 3)) + 6*C(i, 4)
            if d == 2:
                p += i*j*k + C(i, 2) * (C(j, 2) + C(k, 2) - j*k)
            require(p >= endpoint * (i == 8 - d and d in (j, k)), ("pair", d, word))
            totals[d] += p
        for fixed, n, coeffs, den, _ in boxes:
            k = sum(v < 2 for v in word[fixed:fixed+n])
            h = sum(c * C(k, r) for r, c in enumerate(coeffs))
            require(h >= den * (k == n), ("binary", fixed, n, k))
            if not any(word[:fixed]):
                totals[fixed, n] += h
        i, k = word[:3].count(0), sum(v < 2 for v in word[3:])
        h = C(i, 2)*(3 - 2*k + C(k, 2)) + C(i, 3)*(6*k - 9)
        require(h >= 30 * (i == 3 and k == 5), ("connectivity", i, k))
        totals["three fixed"] += h
    scale = Q(512, 4**8)
    require(scale*totals["point"]/1120 == Q(7, 5), "point bound")
    require(scale*totals[1] == 336 and scale*totals[2] == 276, "pair bounds")
    require(scale*totals["three fixed"]/30 == Q(16, 5), "three fixed")
    for fixed, n, _, den, cap in boxes:
        require(scale*totals[fixed, n]/den == cap, ("binary cap", fixed, n))
    print("Prior moment tests: all 65,536 words, all inequalities and masses passed")


def check_fibre(path):
    """Check #1025 witness data without using either of its checkers."""
    data = Path(path).read_bytes()
    require(sha256(data).hexdigest() == WITNESS_SHA256, "unexpected #1025 data hash")
    records = json.loads(data)
    require(len(records) == 37, "wrong record count")
    q = range(4)
    perms = list(permutations(q))
    pid = {p: i for i, p in enumerate(perms)}
    inv = [pid[tuple(p.index(i) for i in q)] for p in perms]

    # Enumerate all ORDERED choices of the four remaining columns.
    # A third parallel edge occurs iff some three rows of the 5-by-4
    # permutation table coincide at one column position.
    admissible = set()
    ordered = 0
    for tail in product(range(24), repeat=4):
        shape = (0,) + tail
        if all(max(row.count(x) for x in q) <= 2 for row in zip(*(perms[k] for k in shape))):
            admissible.add(tuple(sorted(shape)))
            ordered += 1
    require(len(admissible) == 2294, "ordered enumeration")
    print(f"Fibre: {ordered} admissible ordered choices, {len(admissible)} normalized multisets")

    # For each concrete y, collect exactly one basis address for each T.
    # Offsets use the documented binomial-coordinate convention.
    suffixes = list(product(q, repeat=5))
    addresses = []
    for y in suffixes:
        base, parts = 0, []
        for a in q:
            part = []
            for t in combinations(range(5), 4 - a):
                part.append(base + sum(y[u] << (2*j) for j, u in enumerate(t)))
                base += 4**len(t)
            parts.append(part)
        require(base == 2100, "basis size")
        addresses.append(parts)
    left = [(j,)*5 for j in q]
    # Explicit actions on permutation labels, with side exchange handled separately.
    actions = [[pid[tuple(l[p[r[j]]] for j in q)] for p in perms]
               for l in perms for r in perms]
    covered = set()
    inequalities, gaps = 0, []
    for shape, sparse in records:
        require(tuple(shape) in admissible, "inadmissible record")
        coeffs = [0]*2100
        for k, v in sparse.items():
            require(0 <= int(k) < 2100 and type(v) is int, "coefficient")
            coeffs[int(k)] = v
        right = list(zip(*(perms[k] for k in reversed(shape))))
        h3 = {}
        total = 0
        for y, parts in zip(suffixes, addresses):
            f = [sum(coeffs[j] for j in part) for part in parts]
            vals = [sum(C(i, a)*f[a] for a in range(i+1)) for i in q]
            require(min(vals[:3]) >= 0, ("negative off fibre", shape, y))
            inequalities += 3
            h3[y] = vals[3]
            total += sum(C(3, i) * 3**(3-i) * vals[i] for i in q)
        mass = Q(512*total, 4**8)
        require(mass.denominator == 1, "integrated mass")
        for side in (left, right):
            gap = 2*sum(h3[y] for y in side) - mass
            require(gap > 0, ("endpoint", shape, gap))
            gaps.append(gap)
        for action in actions:
            for source in (shape, [inv[p] for p in shape]):
                image = tuple(sorted(action[p] for p in source))
                if image[0] == 0:
                    covered.add(image)
    require(covered == admissible, "missing or spurious normalized shapes")
    print(f"Fibre: {len(covered)} covered, {inequalities} off-fibre checks, "
          f"{len(gaps)} strict endpoints, minimum integer slack {min(gaps)}")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("usage: python3 verify.py [path/to/separating.json]")
    mixed_caps()
    prior_moments()
    if len(sys.argv) == 2:
        check_fibre(sys.argv[1])
    else:
        print("Skipped external #1025 witness file. See README.md to include it.")
