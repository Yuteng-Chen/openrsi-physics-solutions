"""Check the joint support inequalities and the three split-specific bounds."""

import gzip
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from amplitude import ZERO, C, conj

HERE = Path(__file__).resolve().parent
LAM = [Q(".03"), Q(".0135")]
CAP = [Q("1.0114"), Q("1.0296")]


def bound(table, f, w, frac, check_psd):
    count = 5 * 256**2 + 4 * 32896
    with gzip.open(HERE / f"trade{f + 1}.bin.gz", "rb") as stream:
        raw = stream.read(8 * count + 1)
    assert len(raw) == count * 8
    seq = np.frombuffer(raw, dtype="<i8")
    assert seq.min() > -(1 << 41) and seq.max() < (1 << 41)

    def read(t):
        i, j = np.triu_indices(256, 1)
        v = seq[t * 256**2 : (t + 1) * 256**2]
        u = np.diag(v[:256])
        v0 = np.zeros_like(u)
        u[i, j] = u[j, i] = v[256 : 256 + len(i)]
        v0[i, j] = v[256 + len(i) :]
        v0[j, i] = -v0[i, j]
        return u, v0

    tern = [sum(3**j for j in range(8) if i >> j & 1) for i in range(256)]
    a = [row[0] for row in table]
    b = [row[-1] for row in table]
    assert all(z == conj(t) for z, t in zip(b, reversed(b)))
    targets = [[ZERO] * 6561 for _ in range(2)]
    for i in range(256):
        targets[0][tern[i]] = a[i] * C(1 / w)
        for j in range(256):
            if b[j] != ZERO:
                targets[1][tern[i] + tern[j]] += a[i] * b[j]
    targets[1] = [z * C(2000 * LAM[f]) for z in targets[1]]
    i, j = np.triu_indices(256)
    d = np.zeros((256, 256), dtype=np.int64)
    e = np.zeros_like(d)
    err = Q(0)
    for index in range(2):
        u, v = read(index)
        p = np.zeros_like(d)
        q = np.zeros_like(d)
        off = 5 * 256**2 + 2 * 32896 * index
        p[i, j] = p[j, i] = seq[off : off + 32896]
        q[i, j] = q[j, i] = seq[off + 32896 : off + 2 * 32896]
        check_psd(np.block([[u + p, -v + q], [v + q, u - p]]))
        d += u
        e += v
        if index == 0 and f == 0:
            d += u[::-1, ::-1]
            e -= v[::-1, ::-1]
        x = [0] * 6561
        y = [0] * 6561
        for r in range(256):
            for c in range(256):
                k = tern[r] + tern[c]
                x[k] += int(p[r, c])
                y[k] += int(q[r, c])
        residual = Q(0)
        for k, t in enumerate(targets[index]):
            residual += abs(frac(t.x) - Q(x[k], 1 << 40)) + abs(
                frac(t.y) - Q(y[k], 1 << 40)
            )
        err += residual * (2 if index == 0 and f == 0 else 1)
    assert err < Q(1, 10**5)
    mask = np.arange(256)
    for index, t in enumerate((3, 5, 65), 2):
        u, v = read(index)
        check_psd(np.block([[u, -v], [v, u]]))
        ii = (mask[:, None] & (255 ^ t)) + (mask[None, :] & t)
        d += u[ii, ii.T]
        e += v[ii, ii.T]
    assert np.array_equal(d, d.T) and np.array_equal(e, -e.T)
    cap = Q(0)
    for i in range(256):
        limit = Q(1)
        if f == 1 and (i & 184).bit_count() == 2 and 0 < (i & 71).bit_count() < 4:
            limit -= Q(1, 84) / Q(".026")
        row = int(d[i, i]) + sum(
            abs(int(d[i, j])) + abs(int(e[i, j])) for j in range(256) if i != j
        )
        cap = max(cap, (Q(row, 1 << 40) + err) / limit)
    print("Tradeoff", f + 1, "residual", float(err), "upper", float(cap), flush=True)
    assert cap < CAP[f]


def check_tradeoffs(tables, W, low, high, norm2, frac, check_psd):
    for f, tab in enumerate(tables):
        bound(tab, f, W[f], frac, check_psd)
    # Each line gives a strict split-specific upper bound and the second
    # component of a complex test vector whose first component is 10^7.
    tests = [
        (7, Q(".006847"), C(766340, 2123400)),
        (8, high, C(684481, 2074352)),
        (9, low, C(576342, 2009114)),
    ]
    for n, t, z2 in tests:
        z = [C(10**7), z2]
        beta = [
            2 * w * w * norm2(tab[0][1] * z[0] + tab[0][3] * z[1])
            for w, tab in zip(W, tables)
        ]
        loss = n * beta[0] + (11 - n) * beta[1] - t**2 * sum(map(norm2, z))
        assert 0 < loss < min(beta)
        delta = [loss / b for b in beta]
        grid = 10**10
        roots = [Q(math.isqrt(int((1 - d) * grid**2)), grid) for d in delta]
        assert all(0 < r and r * r <= 1 - d for d, r in zip(delta, roots))
        q = Q(".026")
        assert 713 + 6500 * (q + Q(1, 256**2) / q) < W[1] * roots[1]
        base = [((c - 1) / l) ** 2 for c, l in zip(CAP, LAM)]
        extra = [((c - r) / l) ** 2 - b for c, r, l, b in zip(CAP, roots, LAM, base)]
        total = n * base[0] + (11 - n) * base[1] + max(extra)
        assert total < (1000 * t) ** 2
        print(
            "Fixture 1 rows",
            n,
            "scaled last-column squared norm at most",
            float(total),
            "if sigma >=",
            float(t),
        )
    assert high * Q("1.001") < Q(".0069028")
