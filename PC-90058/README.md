# PC-90058 · A sharp joint Chernoff bound and optimal stability

This candidate strengthens a previously answered [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/974). Read the [proof](proof.md) first. [Willy Nilsson's earlier solution](https://github.com/WillyNilsson/open-math-agents/blob/134ea6ab39bf586c6bcbefcdeef1b16146388d1f/research/physics/2026-12-11-exact-affinity-range/chernoff/CHERNOFF_THEOREM.md) already proves the original bound, as well as its logarithmic-width refinement.

The proposed additional result is the exact lower envelope of the quantum Chernoff coefficient at fixed Hilbert distance and trace distance, including the equality cases and quantitative stability at the original projective optimum. The exponent 1/2 in that stability theorem is optimal already for commuting qubits. The argument is analytic and valid for all finite dimensions in the faithful setting. The sharp joint envelope is attained in dimension three.

## Reproduction

Use Python 3 with NumPy and SymPy. The recorded run used Python 3.12.16, NumPy 2.5.5 and SymPy 1.14.0. Run the following from this directory with assertions enabled.

~~~sh
python3 -B check.py
~~~

Compare with [the reference output](check_output.txt). Eight symbolic identities and 490 numerical examples check formulas and limiting cases. The proof of the inequalities is in the manuscript. The calculations do not certify universal matrix inequalities.

## Review priorities

- Check the two positive resolvent kernels used to deduce invariant eigenspaces from equality.
- Verify strictness in the folded exponential comparison in (3) and the moving-order optimization.
- Check that the projected states in (6) span the original space and that the qubit lower example works against every extremizer.
- Compare against independent reverse Pinsker results for Petz divergences. A priority claim is not assumed.

See [the log](log.md) and [technical record](trace/events.jsonl). This is an AI-assisted candidate for independent review, without an official verdict.

## Separate qubit calculation

The [qubit supplement](qubits.md) determines the envelope at order one-half in dimension two. Its optimizing pairs can be noncommuting. The statement is restricted to that order. See the [internal review](review.md) of the main theorem. The final two symbolic checks below the numerical tests verify the derivative and the comparison of the two branches.

## Lean verification

The [formalization guide](lean/README.md) describes the proved components and remaining assumptions. The [replay log](lean/run.log) records the Lean 4.35.0 kernel checks. This is a partial formalization.
