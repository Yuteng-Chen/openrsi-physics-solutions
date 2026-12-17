# Hard squares at every positive activity and every finite range

**Partial result for [PC-90214](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211) · Solver submission · 17 December 2026**

Yuteng Chen · Nanyang Technological University

[Technical note (PDF)](paper.pdf) · [Work log](log.md) · [Local verification output](check_output.txt) · [AI trajectory](trace/README.md) · [Sources](SOURCES.md) · [License](LICENSE.md)

## Result

On the independent sets of a cycle let the transfer matrix have entries $[x\cap y=\varnothing]z^{|y|}$. Let $Q_N$ be the compression to these states of the sum of all translates of a fixed complex density of finite range $r$. Suppose $[Q_N,T_N]=0$ at every sufficiently large circumference. For $z\ne0,-1$, the following are necessary for $Q_N$ to fail eventual scalarity.

* $z$ is an algebraic unit, meaning that both $z$ and $1/z$ are algebraic integers.
* No algebraic conjugate of $z$, including $z$ itself, is a positive real number.
* The pre-projection range is at least **43**.

In particular the conjecture holds for **all finite ranges** on the entire positive real axis, at all allowed rational activities and at all transcendental complex activities. For rationals the only rational units are $1$ and $-1$, of which one is positive and the other is excluded in the question. The range bound holds over the **entire allowed complex domain**. No Hermiticity, reflection symmetry or number conservation is assumed.

The general problem remains open for nonrational algebraic units without a positive real conjugate at larger ranges. These necessary conditions neither construct a counterexample nor guarantee one exists. There is no new classification here at $-1$. We draw no conclusion about nonlocal symmetries or alternative definitions of integrability.

## How the proof fits together

1. The [original reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/reduction.md) and [range-eight proof](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/finite.md) are due to Xinglang Zhang and Zhiqing Cui. We use their independent-word basis, transformed commutator, exclusion of equal-flip ends and base cases. Their finite certificate was replayed in [base.log](base.log).
2. Assume the maximal nonempty canonical length is $r\ge9$. The [boundary identities](hard2/boundary.md) bound the transformed width and control opposite flips. [Interior matrices](hard/bridge.md) and the [closing argument](hard2/close.md) force a nonzero path vector on $m=r-5$ sites satisfying the equation in [the terminal note](hard/end.md). These are implications at arbitrary lengths.
3. At $m=4,5$ use the [independent slice test](NEWTON.md). For every $m\ge6$, the [uniform argument](all-ranges.md) transfers the last two boundary constraints to three matrices. Removing a site transforms matrix words by a rule with nonnegative polynomial coefficients. Two identities in the initial two-dimensional matrices then give a positive-coefficient obstruction and an obstruction with constant term $-1$. These exclude the positive axis and force the reciprocal to be an algebraic integer.
4. In [the leading-degree argument](units.md), those word coefficients count constrained arrays. A unique maximum-occupation configuration gives a monic obstruction, forcing the activity to be an algebraic integer as well. Steps 1–4 give the uniform theorem independently of the larger range computations.
5. The [finite proof](FINITE.md) completes the bound through 42 by checking exact polynomial gcds. The original base cases cover $r\le8$, the independent slice test covers $9\le r\le14$, and the diagonal calculation covers $15\le r\le42$. A canonical length may be smaller than the stated range. Excluding every possible maximal length in this interval proves eventual scalarity for densities of range at most 42.

## Minimal replay

Tested locally on one CPU with CPython 3.12.16 and python-flint 0.9.0. Run from this directory. The two new computations below are offline and require no other input files.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install python-flint==0.9.0
python newton.py 9
python diagonal.py 32
```

Check for a PASS at each $m=4,\ldots,9$ and each $j=5,\ldots,32$. The latter rows correspond to $r=j+10$. See [terminal results](extension.log) and [diagonal results](final-diagonal.log). The separate uniform proof only needs the small cases through $m=5$ after the original base cases.

To replay the proposal's base cases, [get_base.py](get_base.py) downloads seven files from its pinned GitHub commit and checks their SHA-256 hashes. Inspect the upstream code before running it. The files remain under the upstream terms.

```sh
python get_base.py
(cd hard/src && python rank.py && python interpolate.py)
PYTHONPATH=hard/src python hard2/check.py
PYTHONPATH=hard/src python hard2/check_close.py
(cd hard && python direct_check.py)
```

## Additional checks

* [Original polynomial certificate](hard/certificate.py) and [new slice test](newton.py) through 23, with the latter continued to 24. The independent path test changes the terminal equations, compatibility recurrence, column elimination and determinant computation. Both use the prefix lemma.
* [Matrix blocks](block_check.py), [direct array counts](parity.py) and [transfer diagnostics](tests.py) test individual identities. The [word, column and diagonal comparison](compare.py) checks exact coefficients up to $j=22$, with direct word expansions on the smallest cases. The largest ten lengths were covered by repeated diagonal verification. No second full-length implementation is claimed.
* To replay the optional checks, run the following after the minimal replay. The longer commands use more time and memory.

```sh
python block_check.py
python parity.py
python tests.py
python compare.py 22
python newton.py 19
python hard/certificate.py 18
```

## Status and provenance

This expert-review submission has no official checking program. The [combined output](check_output.txt) is from the local command `sh verify.sh --base` after downloading and verifying the upstream inputs. For the two new tests alone use `sh verify.sh`. To check the release file hashes, run `shasum -a 256 -c SHA256SUMS` from this directory.

Yuteng Chen directed the research and selected the result for submission. OpenAI Codex agents developed the derivations, programs and drafts and performed internal cross-checks. See [the trajectory guide](trace/README.md) and [scope comparison](SOURCES.md). The [acceptance message](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211#issuecomment-7800325418) concerns the question itself. No external peer review, grade or priority is claimed.

For the typeset version, compile [paper.tex](paper.tex) with Tectonic using the included [figure](array.pdf). The optional [drawing script](draw_array.py) regenerates it with ReportLab. The figure is illustrative and is independent of the certificate.
