"""Exact tensors for Physics Commons PC-90043. No upstream code required."""

import math
from fractions import Fraction as Q

import numpy as np

SIGNS = np.array([-1, 1, 1, 1], dtype=object)
ETA = np.diag(SIGNS)
REFERENCES = [
    (Q(-78541779197, 38210764800000000), Q(12565539861, 25473843200000000)),
    (
        Q(-323990069813991927999044108288, 58387402263841516946205143405926875),
        Q(169434015838486836522815135744, 525486620374573652515846290653341875),
    ),
]


def fixture(f):
    """Returns scaled covariant momenta and real and imaginary tensor numerators."""
    assert f in (1, 2)
    ts = [
        (0, 0),
        (1, 0),
        (0, 1),
        (1, -1),
        (2 if f == 1 else Q(9, 5), 1),
        (-2, -1),
        (3, -2),
        (-3, 2),
    ]
    es = list(
        map(
            Q,
            (
                ["1/5"] * 3
                + ["-2/5"]
                + (
                    ["-23/80", "-7/80", "3/16", "-1/80"]
                    if f == 1
                    else ["-805/2853", "-314/4755", "2426/14265", "-104/4755"]
                )
            ),
        )
    )
    p, waves, norms = [], [], []
    for (a, b), e in zip(ts, es):
        r = a * a + b * b
        p.append([-e * (1 + r), -2 * a * e, 2 * b * e, e * (1 - r)])
        u = np.array([0, 1 - a * a + b * b, 2 * a * b, 2 * a], dtype=object)
        v = np.array([0, -2 * a * b, -(1 + a * a - b * b), 2 * b], dtype=object)
        w = np.stack(
            [np.outer(u, u) - np.outer(v, v), np.outer(u, v) + np.outer(v, u)]
        ) * Q(1, 2 * (1 + r) ** 2)
        d = math.lcm(*(x.denominator for x in w.flat))
        waves.append(
            np.array([int(x * d) for x in w.flat], dtype=object).reshape(w.shape)
        )
        norms.append(d)
    scale = math.lcm(*(x.denominator for row in p for x in row))
    p = np.array([[int(x * scale) for x in row] for row in p], dtype=object)
    assert not p.sum(axis=0).any()
    for momentum, w in zip(p, waves):
        assert momentum @ ETA @ momentum == 0 and not (momentum @ ETA @ w).any()
        assert not (w @ ETA).trace(axis1=1, axis2=2).any()
    return p, waves, scale**2 * math.prod(norms), ts, es


def sym(x):
    return x + x.swapaxes(-1, -2)


def linear(h, p):
    # [s,a,i,j] = p_i h_ja + p_j h_ia - p_a h_ij
    g = p[:, None, None] * h[:, None, :, :]
    return sym(g.transpose(0, 3, 1, 2)) - g


def submasks(i):
    return [j for j in range(1, i) if i & j == j]


def offsets(subsets, mask):
    indices = {}
    for part in submasks(mask):
        table = {u: i for i, u in enumerate(subsets[part])}
        indices[part] = np.array([table[u & part] for u in subsets[mask]])
    return indices


def contract_conn(c):
    return c.transpose(0, 2, 1, 3).reshape(-1, 4, 16)


def transpose_conn(c):
    return c.transpose(0, 3, 1, 2).reshape(-1, 16, 4)


def einstein_linear(f, root=7):
    """Integers for all real/imaginary basis inputs. Bit 0 is leg 1."""
    mom, waves, den_scale, _, _ = fixture(f)
    order = [i for i in range(8) if i != root] + [root]
    subsets = [[s for s in range(i + 1) if i & s == s] for i in range(128)]
    # Each current is a whole table over assignments of real/imaginary indices.
    # kg = D h, inv = D(g^{-1}), l = D*2*Gamma_lower/i, c = D*2*Gamma/i
    kg, inv, lower, c, dl, ct, cc, dc, ds = ({} for _ in range(9))
    # Process the proper subsets first. The last seven-leg current is amputated.
    for mask in range(1, 128):
        ids = [i for i in range(7) if mask & (1 << i)]
        p = mom[[order[i] for i in ids]].sum(axis=0)
        if len(ids) == 1:
            h = waves[order[ids[0]]]
            d = 1
            il = linear(h, p)
            con = il * SIGNS[:, None, None]
            iv = -(h * SIGNS[:, None] * SIGNS[None, :])
        else:
            n = 1 << len(ids)
            off = offsets(subsets, mask)
            d = math.lcm(*(ds[u] * ds[mask ^ u] for u in off))
            inv_source = np.zeros((n, 4, 4), dtype=object)
            connection = np.zeros((n, 4, 16), dtype=object)
            gauge = np.zeros((n, 4), dtype=object)
            ricci = np.zeros((n, 4, 4), dtype=object)
            for a in off:
                b = mask ^ a
                ia, ib = off[a], off[b]
                coef = d // (ds[a] * ds[b])
                inv_source += (kg[a][ia] @ inv[b][ib]) * coef
                connection += (inv[a][ia] @ lower[b][ib]) * coef
                gauge += (inv[a][ia].reshape(n, 1, 16) @ dl[b][ib]).reshape(n, 4) * coef
                quadratic = cc[a][ia] @ ct[b][ib]
                quadratic -= (dc[a][ia].reshape(n, 1, 4) @ c[b][ib]).reshape(n, 4, 4)
                ricci += quadratic * coef
            # Nonlinear source at this order. ricci represents four times Ricci.
            con0 = connection.reshape(n, 4, 4, 4)
            trace = con0.trace(axis1=1, axis2=2)
            ricci -= 2 * (p @ connection).reshape(n, 4, 4)
            ricci += 2 * trace[:, :, None] * p
            reduced = ricci + sym(gauge[:, :, None] * p)
            assert not (ricci - ricci.swapaxes(1, 2)).any()
            s = p @ ETA @ p
            if mask == 127:
                assert (
                    s == 0
                    and not (
                        2 * p @ ETA @ ricci
                        - (ricci @ ETA).trace(axis1=1, axis2=2)[:, None] * p
                    ).any()
                )
                final = -(reduced.reshape(n, 16) @ waves[root].reshape(2, 16).T)
                raw = np.r_[final[:, 0], final[:, 1]]
                idx = [
                    sum(((s >> j) & 1) << k for k, j in enumerate(order))
                    for s in range(256)
                ]
                return raw[idx], 2 * d * den_scale
            assert s != 0
            # Add the missing linear solution h = -reduced/(2*s), increasing
            # the common denominator. Check the full gauge and Ricci residuals.
            factor = 2 * abs(s)
            h = -reduced if s > 0 else reduced
            d *= factor
            il = linear(h, p)
            con = con0 * factor + il * SIGNS[:, None, None]
            iv = -(inv_source * factor + h * SIGNS[None, :]) * SIGNS[:, None]
            assert not (gauge * factor + (il @ ETA).trace(axis1=2, axis2=3)).any()
            assert not (
                ricci * factor
                - 2
                * (p @ ((il * SIGNS[:, None, None]).reshape(n, 4, 16))).reshape(n, 4, 4)
                + 2
                * (il * SIGNS[:, None, None]).trace(axis1=1, axis2=2)[:, :, None]
                * p
            ).any()
            assert not (iv - iv.swapaxes(1, 2)).any()
        kg[mask] = h
        inv[mask] = iv
        lower[mask] = il.reshape(-1, 4, 16)
        dl[mask] = lower[mask].transpose(0, 2, 1)
        c[mask] = con.reshape(-1, 4, 16)
        ct[mask] = transpose_conn(con)
        cc[mask] = contract_conn(con)
        dc[mask] = con.trace(axis1=1, axis2=2)
        ds[mask] = d


def einstein(f, root=7):
    vals, d = einstein_linear(f, root)
    real = np.zeros(256, dtype=object)
    imag = real.copy()
    for i, a in enumerate(vals):
        (imag if i.bit_count() % 2 else real)[i] = (-1) ** (i.bit_count() // 2) * a
    # Walsh-Hadamard signs convert the real/imaginary insertions to + or -.
    for v in (real, imag):
        for k in range(8):
            y = v.reshape(-1, 2, 1 << k)
            x0, x1 = y[:, 0].copy(), y[:, 1].copy()
            y[:, 0], y[:, 1] = x0 + x1, x0 - x1
    assert all(
        real[i] == imag[i] == 0 for i in range(256) if i.bit_count() in (0, 1, 7, 8)
    )
    assert all(
        real[i] == real[255 - i] and imag[i] == -imag[255 - i] for i in range(256)
    )
    refs = Q(real[160], d), Q(imag[160], d)
    assert refs == REFERENCES[f - 1], refs
    return [(Q(a, d), Q(b, d)) for a, b in zip(real, imag)]
