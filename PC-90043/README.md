# An explicit eleven-rate design and a certified global enclosure for PC-90043

**Partial result.** For the eight-graviton contact problem [PC-90043](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090043) and the units of [proposal #729](https://github.com/OpenRSI-Foundation/physics-commons/issues/729), I obtain

$$
0.00661222 \leq \sigma_{\min}(G(D_*)) \leq \Lambda \leq 0.006895.
$$

The design uses seven rates from fixture 1 and four from fixture 2. Under the specified Euclidean error model its weakest local response is at least 95.89% of the largest possible. The enclosure width divided by its lower endpoint is $14139/330611$, about 4.28%. Every optimizer uses seven or eight rates on fixture 1. The requested 0.1% width and the exact optimizing design remain open.

The [pinned baseline](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/eight-graviton-rate-design/baseline.md) proves local identifiability. This contribution supplies a quantitative conditioning guarantee on an explicit panel, together with a limit on every admissible panel. The global estimate couples the first four columns, whose amplitudes depend only on the extreme helicity words, to the last real contact column. A quadratic decomposition on products of disjoint subsets and a sum of partial transposes control their interference with the entire Einstein tree. A tensor-product Bernstein calculation covers the remaining region of fixture 2. A simplex inequality for the eleven individual rows makes the final upper bound strictly smaller than the value of a fractional design with the same total weight.

## Reproduce

The default check needs Python 3.11 or later, NumPy and SymPy. Tested on Python 3.12.16 with NumPy 2.5.5 and SymPy 1.14.0.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy sympy
.venv/bin/python -B verify.py
```

The default run works offline after installation. It computes all 512 pure Einstein amplitudes and their contact rows, verifies both specified calibration values and all 112 two-minus or two-plus checks, rebuilds the mixed Jacobian, and verifies both bounds. The SVD on screen is diagnostic. Integer or rational tests determine acceptance. The weighted examples prove a strict gap. Even a globally optimal eleven-rate panel cannot meet the requested 0.1% tolerance using an upper bound valid for the continuous-weight relaxation.

For a cross-check, the following run recomputes the full tables with two further choices of amputated leg. It also compares 300 archived modular rates, using the synthetic multiplier from the archive only in that comparison.

```sh
curl -fsSL 'https://raw.githubusercontent.com/JHollenb/physics-commons-results/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/eight-graviton-rate-design/checks/polarized-rates.json' -o polarized-rates.json
.venv/bin/python -B verify.py --extra-roots --archive polarized-rates.json
```

The receipt is hash checked and read only as JSON. All executable code for the verifier is included here.

## Files

| File | Contents |
|---|---|
| [proof.md](proof.md) | Exact construction, upper bound and verification details |
| [design.json](design.json) | Eleven settings. Each of the eight ordered ket entries is an integer quadruple $[a,b,c,d]$ meaning $(a+ib,c+id)/\sqrt{a^2+b^2+c^2+d^2}$. Entries for outgoing legs give the analyzer kets before the required conjugation and swap. |
| [jacobian_scaled.csv](jacobian_scaled.csv) | Eleven rows and eleven columns in proposal order. Divide by $10^{15}$ for the componentwise floors, with each downward error less than $10^{-15}$. |
| [ppt1.bin.gz](ppt1.bin.gz) and [ppt2.bin.gz](ppt2.bin.gz) | Integer quadratic and partial-transpose certificates in the format documented in Section 3 |
| [trade1.bin.gz](trade1.bin.gz), [trade2.bin.gz](trade2.bin.gz) and [tradecheck.py](tradecheck.py) | Joint response bounds and the unit-weight test of Section 5 |
| [relaxations.json](relaxations.json) | Three fractional designs demonstrating limitations of additive upper bounds |
| [tensors.py](tensors.py) | Batched integer Einstein current recursion and calibration tests |
| [amplitude.py](amplitude.py) | Exact contact tensors and Hodges determinant tests |
| [verify.py](verify.py) | Lower and upper certificate checks |
| [archive.py](archive.py) | Optional independent evaluation against the pinned receipt |
| [check_output.txt](check_output.txt) | Output from the extended run, a local check by the contributor |
| [log.md](log.md) and [trace/](trace/) | Research log and timestamped records with sensitive details removed |

## Sources and scope

The calculation uses the [posted kinematics, contact coordinates and rate definition](https://github.com/OpenRSI-Foundation/physics-commons/issues/729). The fixed conventions and current method are drawn from Jacob Hollenbeck's [baseline](https://github.com/JHollenb/physics-commons-results/tree/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/eight-graviton-rate-design), especially the [tree normalization](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/eight-graviton-rate-design/checks/g17_eight_graviton_matching.py), [Fourier equations](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/eight-graviton-rate-design/checks/einstein_four_graviton_perturbiner.py) and [archived phase cycles](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/eight-graviton-rate-design/checks/polarized-rates.json). [Hodges (2012)](https://arxiv.org/abs/1204.1930) supplies the independent MHV determinant formula in the normalization used by the proposal.

This is a result for the stipulated tree model. It makes no claim about experimental feasibility, loop corrections or recovery away from the Einstein point. An OpenAI Codex agent developed the argument and implementation. The computations used no experimental data.
