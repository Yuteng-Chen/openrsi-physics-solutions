"""Rebuild the amplitude tensors and check every bound in the PC-90043 note."""

import argparse
import gzip
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from amplitude import ZERO, C, all_amplitudes, conj
from tensors import einstein

HERE = Path(__file__).resolve().parent
LOW = Q("0.00661222")
HIGH = Q("0.006895")
W = [Q("429.62"), Q("947.3")]


def frac(x):
    return Q(int(x.numerator), int(x.denominator))


def norm2(z):
    return frac(z.x * z.x + z.y * z.y)


def exact_rows(tables, data):
    g = []
    for row in data:
        assert row["fixture"] in (1, 2) and len(row["kets"]) == 8
        coeff = [C(1)]
        den = 1
        for i, ket in enumerate(row["kets"], 1):
            assert len(ket) == 4 and all(type(x) is int for x in ket)
            den *= sum(x * x for x in ket)
            assert den > 0
            a, b = C(*ket[:2]), C(*ket[2:])
            if i in (1, 2, 3, 7):
                a, b = conj(b), conj(a)
            coeff = [u * v for v in (a, b) for u in coeff]
        table = tables[row["fixture"] - 1]
        mixed = [sum((w * z for w, z in zip(coeff, col)), ZERO) for col in zip(*table)]
        g.append([2 * frac((conj(mixed[0]) * b).x) / den for b in mixed[1:]])
    return g


def check_design(tables):
    data = json.loads((HERE / "design.json").read_text())
    assert len(data) == 11
    g = exact_rows(tables, data)
    # A floor truncation has spectral error < 11/scale by the Frobenius bound.
    scale = 10**15
    r = np.array([[int((x * scale) // 1) for x in row] for row in g], dtype=object)
    csv = "\n".join(",".join(map(str, row)) for row in r) + "\n"
    assert csv == (HERE / "jacobian_scaled.csv").read_text()
    b = LOW * scale + 11
    assert b.denominator == 1
    a = r.T @ r - b.numerator**2 * np.eye(11, dtype=object)
    positive(a)
    u = np.array(
        [
            44215455,
            86936250,
            -15054249,
            15869801,
            74018,
            -486527,
            -624943,
            -200646,
            65569,
            -53058,
            2814412,
        ],
        dtype=object,
    )
    b = Q("0.0066123") * scale - 11
    assert b.denominator == 1
    assert (r @ u) @ (r @ u) < b.numerator**2 * (u @ u)
    print("Certified design lower bound", float(LOW))
    print(
        "Numerical singular values for orientation only",
        np.linalg.svd(r.astype(float) / scale, compute_uv=False),
    )


def positive(a):
    assert a.shape == (11, 11) and a.dtype == object
    assert np.array_equal(a, a.T)
    # Integer-preserving symmetric elimination. Sylvester's criterion.
    prev = 1
    for _ in range(11):
        t = a[0, 0]
        assert type(t) is int and t > 0
        updated = t * a[1:, 1:] - np.outer(a[1:, 0], a[0, 1:])
        assert all(x % prev == 0 for x in updated.flat)
        a = updated // prev
        prev = t


def relaxations(tables):
    examples = json.loads((HERE / "relaxations.json").read_text())
    targets = [
        (8, 3, 13, "0.0069028"),
        (8, 8, 11, "0.0067609"),
        (7, 7, 11, "0.0067306"),
    ]
    assert len(examples) == len(targets)
    scale = 10**15
    for example, (n, k, m, t) in zip(examples, targets):
        assert example["total_weight_fixture_1"] == n and example["lower"] == t
        den = example["denominator"]
        assert type(den) is int and den > 0
        data = example["settings"]
        assert len(data) == m
        assert [r["fixture"] for r in data] == [1] * k + [2] * (m - k)
        w = [r["numerator"] for r in data]
        assert all(type(v) is int and v > 0 for v in w)
        assert sum(w[:k]) == n * den and sum(w[k:]) == (11 - n) * den
        g = exact_rows(tables, data)
        r = np.array([[int(x * scale // 1) for x in row] for row in g], dtype=object)
        b = Q(t) * scale + 11
        assert b.denominator == 1
        a = r.T @ np.diag(
            np.array(w, dtype=object)
        ) @ r - den * b.numerator**2 * np.eye(11, dtype=object)
        positive(a)
        print(
            "Fractional example with",
            m,
            "settings, split",
            k,
            m - k,
            "weight totals",
            n,
            11 - n,
            "exceeds",
            t,
        )


def check_psd(x):
    """x is a 2^40-scaled symmetric integer matrix.

    Floating Cholesky only proposes an approximate factor. The acceptance test
    uses an exactly reconstructed, strictly diagonally dominant remainder.
    """
    assert x.dtype == np.int64 and x.shape == (512, 512) and np.array_equal(x, x.T)
    assert x.min() > -(1 << 41) and x.max() < (1 << 41)
    m = x * (1 << 16)  # scales the matrix to 2^56, entries <2^57
    t = np.linalg.cholesky(x.astype(float) / (1 << 40) - np.eye(512) * 3e-6)
    assert np.isfinite(t).all() and abs(t).max() < 2
    u = np.rint(t * (1 << 28)).astype(np.int64)
    # Cauchy-Schwarz also bounds the sum of absolute products in any
    # integer dot product. The matrix subtraction therefore cannot overflow.
    assert all(sum(int(a) ** 2 for a in row) < (1 << 59) for row in u)
    d = m - u @ u.T
    assert all(
        int(d[i, i]) > sum(abs(int(v)) for j, v in enumerate(row) if i != j)
        for i, row in enumerate(d)
    )


def gram(primary, f):
    """Product-state bounds using positive partial transposes in the dual."""
    count = 4 + 4 * 256**2 + 2 * 3280
    with gzip.open(HERE / f"ppt{f}.bin.gz", "rb") as stream:
        raw = stream.read(8 * count + 1)
    assert len(raw) == count * 8
    seq = np.frombuffer(raw, dtype="<i8")
    assert seq.min() > -(1 << 41) and seq.max() < (1 << 41)
    unit = int(seq[0])
    assert unit in (430, 948) and list(seq[1:4]) == [3, 5, 65]
    scale = Q(unit, 1 << 40)
    i, j = np.triu_indices(256, 1)

    def read_hermitian(index):
        pos = 4 + index * 256**2
        z = seq[pos : pos + 256**2]
        re = np.diag(z[:256])
        im = np.zeros_like(re)
        re[i, j] = re[j, i] = z[256 : 256 + len(i)]
        im[i, j] = z[256 + len(i) :]
        im[j, i] = -im[i, j]
        return re, im

    d, e = read_hermitian(0)
    # P is supported on unordered, disjoint, distinct mask pairs.
    r, s = np.zeros_like(d), np.zeros_like(d)
    real, imag = seq[-6560:-3280], seq[-3280:]
    num = [ZERO] * 256
    k = 0
    for a in range(256):
        for b in range(a + 1, 256):
            if a & b:
                continue
            r[a, b] = r[b, a] = int(real[k])
            s[a, b] = s[b, a] = int(imag[k])
            num[a | b] += C(2 * int(real[k]), 2 * int(imag[k]))
            k += 1
    assert k == 3280
    check_psd(np.block([[d + r, -e + s], [e + s, d - r]]))
    err = Q(0)
    for a, z in zip(primary, num):
        v = a - z * C(scale)
        err += abs(frac(v.x)) + abs(frac(v.y))
    assert err < Q(1, 100000)
    print("Fixture", f, "complex polynomial residual l1 bound", float(err))
    mask = np.arange(256)
    for index, t in enumerate((3, 5, 65), 1):
        u, v = read_hermitian(index)
        check_psd(np.block([[u, -v], [v, u]]))
        # Partial transpose swaps the selected bits of the row and column.
        ii = (mask[:, None] & (255 ^ t)) + (mask[None, :] & t)
        d += u[ii, ii.T]
        e += v[ii, ii.T]
    if f == 1:
        d = d + d[::-1, ::-1]
        e = e - e[::-1, ::-1]
        err *= 2
    assert np.array_equal(d, d.T) and np.array_equal(e, -e.T)
    # All rows of the Hermitian remainder are tested by diagonal dominance.
    cap = Q(0)
    for i in range(256):
        limit = Q(1)
        if f == 2 and (i & 184).bit_count() == 2 and 0 < (i & 71).bit_count() < 4:
            limit -= Q(50, 147)
        row = int(d[i, i]) + sum(
            abs(int(d[i, j])) + abs(int(e[i, j])) for j in range(256) if i != j
        )
        cap = max(cap, (scale * row + err) / limit)
    assert cap < W[f - 1]
    print("Fixture", f, "partial transpose bound", float(cap))


def bernstein(primary):
    """Bound |h| minus 6500 times the two extreme probabilities."""
    scale = 1 << 40
    table = np.zeros(3**8, dtype=np.int64)
    for mask, a in enumerate(primary):
        j = sum(3**k for k in range(8) if mask >> k & 1)
        table[2 * j] += (713 + (6500 if mask in (0, 255) else 0)) * scale
        z = norm2(a) * (scale >> mask.bit_count()) ** 2
        w = math.isqrt(z.numerator // z.denominator) + 1
        assert 0 < w < 1 << 56
        table[j] -= w
        table[6560 - j] -= w
    # No index receives more than one term from each of the two maps
    # j and 6560-j. Every subdivision coefficient is a convex combination
    # rounded down. Integer operations below are strictly inside int64.
    assert abs(table).max() < 1 << 57
    checked = 0

    def visit(net, depth):
        nonlocal checked
        if depth >= 8 and np.min(net) >= 0:
            checked += 1
            return
        assert depth < 72
        # The active leg is the leading tensor axis, rotated to the end.
        a, b, c = net.reshape(3, -1)
        m = (a + 2 * b + c) >> 2
        left = np.stack((a, (a + b) >> 1, m), axis=1)
        right = np.stack((m, (b + c) >> 1, c), axis=1)
        visit(left, depth + 1)
        visit(right, depth + 1)

    original = table.reshape((3,) * 8).transpose().copy()
    visit(original, 0)
    print("Bernstein leaves", checked)
    # If both extreme probabilities are <=7/200, their sum is at most 9/250.
    q = Q(7, 200)
    assert q + Q(1, 256**2) / q < Q(9, 250)
    assert 713 + 6500 * Q(9, 250) < W[1]


def upper(tables):
    for f, table in enumerate(tables, 1):
        primary = [row[0] for row in table]
        assert all(a == conj(b) for a, b in zip(primary, reversed(primary)))
        assert all(row[1:5] == [ZERO] * 4 for row in table[1:255])
        assert all(a == conj(b) for a, b in zip(table[0][1:5], table[255][1:5]))
        assert table[0][2] == table[0][1] * C(0, 1) and table[0][4] == table[0][3] * C(
            0, 1
        )
        gram(primary, f)
        if f == 2:
            bernstein(primary)
    # 2 x 2 Hermitian upper comparison. A negative shifted determinant
    # certifies lambda_min strictly below LOW^2 for counts 2 through 6.
    for n in range(2, 7):
        d0 = d1 = Q(0)
        cross = ZERO
        for count, tab, w in zip((n, 11 - n), tables, W):
            c0, c1 = tab[0][1], tab[0][3]
            coeff = 2 * count * w * w
            d0 += coeff * norm2(c0)
            d1 += coeff * norm2(c1)
            cross += C(coeff) * conj(c0) * c1
        assert (d0 - LOW**2) * (d1 - LOW**2) - norm2(cross) < 0
        print("Fixture 1 row count", n, "strict upper bound", float(LOW))
    # The remaining three splits use a joint bound on the extreme-helicity
    # response and the real A2 contact. Its proof needs the individual rows.
    from tradecheck import check_tradeoffs

    check_tradeoffs(tables, W, LOW, HIGH, norm2, frac, check_psd)
    print("Certified global upper bound", float(HIGH))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--extra-roots", action="store_true")
    ap.add_argument("--archive", type=Path)
    args = ap.parse_args()
    tables = []
    for f in (1, 2):
        t = all_amplitudes(f)
        if args.extra_roots:
            for root in (0, 2):
                assert [C(x, y) for x, y in einstein(f, root)] == [row[0] for row in t]
        print(
            "Checked fixture",
            f,
            "including calibration and all two-minus/two-plus amplitudes",
        )
        tables.append(t)
    if args.archive:
        from archive import compare

        compare(tables, args.archive)
    check_design(tables)
    upper(tables)
    relaxations(tables)
    print("PASS. Partial result. Relative enclosure width", (HIGH - LOW) / LOW)
