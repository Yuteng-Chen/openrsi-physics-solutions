"""Optional independent replay against the pinned author's modular receipt."""

import hashlib
import json
from fractions import Fraction as Q
from sys import argv

from amplitude import ZERO, C, all_amplitudes


def compare(tables, path):
    with open(path, "rb") as stream:
        raw = stream.read()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "379e753ffaeaa15e0856df2362ec7ce1b1c5e0f60b5804974e755a0841d09e84"
    )
    receipt = json.loads(raw)
    m = 109**3
    assert receipt["native_modulus"] == m
    iroot = next(x for x in range(33, m, 109) if not (x * x + 1) % m)

    def residue(q):
        return int(q.numerator) * pow(int(q.denominator), -1, m) % m

    def mod(z):
        return (residue(z.x) + iroot * residue(z.y)) % m

    synthetic = list(
        map(
            Q,
            [
                "2/13",
                "1/7",
                "-5/17",
                "1/11",
                "4/11",
                "-1/17",
                "1/7",
                "1/13",
                "3/17",
                "2/19",
                "-3/19",
            ],
        )
    )
    coeffs = [C(t * Q(109, 2**18)) for t in synthetic]
    count = 0
    for rows, tag in zip(tables, ["first_geometry", "second_geometry"]):
        eh = [mod(r[0]) for r in rows]
        cont = [mod(sum((x * y for x, y in zip(coeffs, r[1:])), ZERO)) for r in rows]
        ref = 160
        assert receipt[tag]["reference_tree_residues"] == [eh[ref], eh[255 ^ ref]]
        for rnd in receipt[tag]["rounds"]:
            for case in rnd["cases"]:
                sign = case["injection_sign"]
                amp = [(x + sign * y) % m for x, y in zip(eh, cont)]
                assert amp[ref] == case["restored_reference"]
                panels = [(255 ^ ref, case["mirror"])]
                for key, p in case["targets"].items():
                    target = 255 ^ ((1 << int(key)) - 1)
                    assert amp[target] == p["restored_amplitude"]
                    assert eh[target] == p["tree_amplitude"]
                    panels.append((target, p))
                    if key == "8":
                        panels.append(
                            (
                                target,
                                p["three_step_control_with_empty_intermediate_sector"],
                            )
                        )
                for target, panel in panels:
                    mask = target ^ ref
                    values = panel["normalized_rate_residues"]
                    roots = rnd["phase_nodes"][str(len(values))]
                    for phase, value in zip(roots, values):
                        forward = reverse = 0
                        for j in range(256):
                            if j & ~mask:
                                continue
                            forward += amp[ref ^ j] * pow(phase, j.bit_count(), m)
                            reverse += amp[255 ^ ref ^ j] * pow(
                                phase, -j.bit_count(), m
                            )
                        assert (forward * reverse) % m == value
                        count += 1
    assert count == 300
    print("Matched", count, "archived phase-cycle rates modulo", m)


if __name__ == "__main__":
    compare([all_amplitudes(f) for f in (1, 2)], argv[1])
