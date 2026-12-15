# Problem 78 · Support of an AME state of eight ququarts

**Partial result for independent review.** A four-wise uniform probability distribution on eight four-letter coordinates is either uniform on 512 words or supported on at least **556** words. With the previously published array exclusion, a hypothetical AME(8,4) must therefore have at least 556 nonzero amplitudes in every local orthonormal product basis. This extends the 544 lower bound of [Titov #1025](https://github.com/OpenRSI-Foundation/physics-commons/issues/1025) by twelve. It leaves [the existence question](https://openrsi.foundation/openrsi-physics/#task-frontier-ame-8-4) open.

Start with [proof.md](proof.md). Sections 3–6 use low-degree moment bounds, complementary binary boxes and the excess budget. Sections 7–9 rule out the remaining distributions by affine geometry over the two-element field and a parity argument. Section 10 uses the earlier quantum obstruction at 512. [audit.md](audit.md) documents every external input and the independent checks.

## Reproduction

Use Python 3.10 or newer (standard library), a C++17 compiler supporting the usual GCC or Clang bit intrinsics, and optionally Lean 4.35.0. Run the following commands in this directory. Only the first command needs network access. It downloads the earlier integer coefficients as data. The Python verifier checks their SHA-256 before use.

~~~sh
curl -fsSL https://raw.githubusercontent.com/DTitovAI/physics-commons-research/9aff21c9753200bcf118837abf4086bfd31639b3/problem-78-gap/separating.json -o separating.json
python3 -I -B verify.py separating.json
python3 -I -B check_mass12.py
python3 -I -B check_auxiliary.py
python3 -I -B check_tensors.py
python3 -I -B audit.py
python3 -I -B audit556.py
c++ -std=c++17 -O3 -Wall -Wextra arrays.cpp -o arrays
./arrays
lean Local.lean
~~~

Compare with [check_output.txt](check_output.txt) and [lean-check.txt](lean-check.txt). Without the earlier data, the other checks work offline and running the first verifier without an argument skips just the bipartite-certificate check. The [Lean file](Local.lean) proves two local obstructions under the stated hypotheses. The proof as a whole is written mathematics. The standard benchmark requires an exact state on all 35 cuts or a full formal nonexistence proof. There is no official score or checker verdict for this partial claim.

## Earlier work and disclosure

- [Titov #364](https://github.com/OpenRSI-Foundation/physics-commons/issues/364) gives the moment bounds for nearby words. [Chen #794](https://github.com/OpenRSI-Foundation/physics-commons/issues/794) proves the distance-four array exclusion, used only for the quantum conclusion. [Chen #1020](https://github.com/OpenRSI-Foundation/physics-commons/issues/1020) gives related formal reductions.
- [Titov #1025](https://github.com/OpenRSI-Foundation/physics-commons/issues/1025) supplies the previous support gap, eight-word fibre rigidity, projection and excess lemmas, and the quantum distance step. Its pinned proof and certificate file are linked in [audit.md](audit.md). [Titov #1044](https://github.com/OpenRSI-Foundation/physics-commons/issues/1044) addresses approximate states and discarded mass through 543 coefficients. The present result targets exact support.
- This work uses community results posted after the benchmark freeze. OpenAI Codex with parallel agents performed mathematical exploration, proof drafting and cross-checks. Exploratory optimization used SciPy. The proof relies on no numerical optimizer verdict. [log.md](log.md) and the [redacted activity excerpt](trace/README.md) document the development, including abandoned lower targets and exploratory methods.
