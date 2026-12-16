# Scalar Hermitian exclusion through radius 3/2

Yuteng Chen · Nanyang Technological University · [PC-90066](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012)

[Short proof](proof.md) · [Verification output](replay.log) · [Work log](log.md) · [Technical record](trace/README.md)

On every four-vertex deletion of the 112-point elliptic quadric, every unit-diagonal Hermitian fit at positive Frobenius distance at most 1.5 from the diagonal-unitary orbit of the canonical fit strictly increases the trace square-root objective. A comparison with a matrix at distance four from rank 22 controls the spectral tail. This is a single-copy negative result for a particular certificate. The minimum graph order remains open.

The [earlier 0.75 proof](../supplement/radius/proof.md) supplies the Gram estimate. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/1130) extended the radius to 1. Their spectral gap and Perron bounds enter the new proof, which uses [Li's criterion](https://arxiv.org/abs/2612.15316v1).

## Reproduction

Use the full repository at the pinned revision. Run from this directory with Python 3.10+, NumPy, SciPy, SymPy, Bash, a C++17 compiler and Lean 4.35.0 (Std only).

    shasum -a 256 -c SHA256SUMS
    bash verify.sh

Set PYTHON and CXX to override the interpreter and compiler. The first lines of the output are for the new radius. The last lines reproduce the older inputs, including the 68 integer Gram tests. No GPU is needed.

[Radius.lean](Radius.lean) verifies the polynomial implications for the tail lower bound and strict final gain in an ordered commutative ring. [constants.py](constants.py) checks the other scalar comparisons over the rationals. The operator inequalities, orbit argument, spectral decomposition and calculus remain written arguments. There is no official checker for this problem.
