# PC-90214 research log

This index was compiled from the original [time-stamped tool record](trace/events.jsonl) and computation logs. Times below are UTC on 17 December 2026. The two research periods lasted about 46 minutes of wall time in total, with overlapping agents. The interval between periods and later submission preparation are excluded.

## Discovery and initial tests

* **10:11–10:19**. Checked the problem, fetched the original reduction and studied maximal-width endpoint words. The boundary draft (boundary-010) and a failed coefficient check (boundary-011) preceded the separate one-sided closing lemma (boundary-014). The exploratory path test in terminal-004 examined the remaining vector equation.
* **10:25–10:28**. The first polynomial elimination attempts stopped at 6 and 8 (lead-044 and lead-049). The next saturation attempt had a factorization interface error (lead-051). The final implementation tracks common factors and tests exceptional specializations separately. The draft at lead-055 connects the two interior matrices to a common image and a necessary path eigenvector.
* **10:28–10:37**. Keeping only the terminal constraints loses information. At path length 3 and activity −2 the two vectors at the end of [the terminal note](hard/end.md) can be independent. This small example explains the iterated test. It is outside the main range and does not refute the problem. The [first certificate](hard/cert5.log) uses the scalar relation and reaches range 23.

## Independent checks and the uniform argument

* **11:43–11:51**. Revisited the proof and literature in parallel with a new computation. The new method shares the prefix lemma but uses different terminal constraints, column operations and determinant interpolation. See computations-009 and computations-039. At path length 19 the two residual linear factors give rank pairs (29,29) and (33,33), extending this route to range 24. See [extension.log](extension.log). The prior-art search included the proposal and transfer-matrix work (prior-art-030).
* **11:52–11:55**. The site-removal proof in lead-112 converts a hypothetical nonzero charge to polynomial identities. The intermediate equation for the squared letter needed a factor of z. The corrected left side is $z^2 W$ (lead-114). Eliminating the scalar gives polynomials with constant terms 5 and −1. Counting maximum configurations then gives a monic polynomial (lead-118).
* **11:58–12:02**. The diagonal program (lead-129) changes coordinates to keep the state space small. The run in computations-061 reached range 42 with gcd proportional to $(z+1)^{17}$. The [comparison](compare.log) checks all nine word polynomials at 22 step counts (lead-140). Only the diagonal route covers the last ten step counts.

## Reproduction

Run in the material directory with CPython 3.12.16 and python-flint 0.9.0. The historical commands in the trajectory use several scratch directories. These commands operate on the released versions.

```sh
python get_base.py
sh verify.sh --base
python block_check.py
python parity.py
python tests.py
python compare.py 22
python newton.py 19
python hard/certificate.py 18
```

The first step fetches the seven pinned upstream files. Inspect their contents before the second step. The second step reruns the proposal, boundary and interior diagnostics, six terminal lengths and 28 diagonal lengths. See [check_output.txt](check_output.txt). Its lines concerning −1 come from the proposal's base calculation. The two excluded activities are 0 and −1. The later commands are optional cross-checks. Elapsed times vary by machine. There is no official checking program for this problem.
