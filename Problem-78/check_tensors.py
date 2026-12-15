#!/usr/bin/env python3
"""Check the two small parity identities for six binary boxes over F_2.

Each factor has three possible nonzero vectors (01, 10, 11), each used twice.
Labelling the three pairs in a different order is a change of basis. Relabel
the six tensor slots once to fix the first matching. Enumerate all remaining
pairings, including ones not arising in the support argument.
"""
from collections import Counter
from itertools import combinations, product


def matchings(labels):
    if not labels:
        yield ()
        return
    a, *rest = labels
    for j, b in enumerate(rest):
        for sub in matchings(rest[:j] + rest[j+1:]):
            yield ((a, b),) + sub


def tensor(v, factor):
    # Each 1-bit of v contributes a copy of the two-bit factor.
    return sum(factor << (2*k) for k in range(v.bit_length()) if (v >> k) & 1)


def audit():
    pairs = list(matchings(range(6)))
    if len(pairs) != 15:
        raise ValueError("pairing count")
    coords = [tuple(next(i+1 for i, pair in enumerate(m) if x in pair)
                    for x in range(6)) for m in pairs]
    for size in (3, 4):
        checked = exceptional = 0
        for other in product(range(15), repeat=size-1):
            ids = (0,) + other
            vectors = [1]*6
            for k in ids:
                vectors = [tensor(v, w) for v, w in zip(vectors, coords[k])]
            sums = [0]
            for v in vectors:
                sums.extend([x ^ v for x in sums])
            for mask, result in enumerate(sums):
                checked += 1
                if result:
                    continue
                counts = Counter(v for i, v in enumerate(vectors) if (mask >> i) & 1)
                if all(m % 2 == 0 for m in counts.values()):
                    continue
                if size != 3 or mask != 63 or any(
                    set(pairs[i]) & set(pairs[j]) for i, j in combinations(ids, 2)
                ):
                    raise ValueError((ids, mask, vectors))
                exceptional += 1
        print(f"{size} factors: {checked} subset checks, {exceptional} unpaired zeros")


if __name__ == "__main__":
    audit()
