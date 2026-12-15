# PC-90064 · Can finite snapshots detect unavoidable hidden dissipation?

**Partial result.** [The proof](proof.md) gives a sufficient window for the robust positivity question at every finite observable rank and settles the exact-versus-robust implication for arbitrary alphabets with conditional word ranks at most two, plus a class allowing unbounded conditional ranks. The [official problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009) allows unrestricted finite hidden architectures, unbounded rates and a fixed sampling interval.

For total reflected word rank $r$ and $d$ active labels, the robust floor is positive exactly when the $2(r-d)+3$ frame law has positive total-variation distance from finite equilibrium models. An $\varepsilon$ match in this window propagates to the entire $L$-frame law with total-variation error $O_P(\min\{L\sqrt{\varepsilon},L^2\varepsilon\})$. The constants are explicit. When each label contributes rank one or two, a zero robust floor forces an exact reversible continuous-time model on the minimal number $r$ of states. There may be arbitrarily many rank-two labels.

Theorem 3 also allows higher-rank labels when every such label has a one-dimensional total incoming range in the canonical log-generator. A counterexample must feature at least one label with conditional rank at least three and incoming rank at least two. This last case remains open. The window statement does not furnish an algorithm for computing the unrestricted distance.

## Review

1. Check the short-word recurrence and the two error estimates in Section 1 of [proof.md](proof.md).
2. Check how fixed-grid approximation leads to positive fractional-time words in Section 2. The exact finite target gives invertibility and mixing.
3. Check the two-sided sector inequalities and the common choice of coordinates in Section 3, then the eigenbasis construction and rank-one factorization for higher-rank labels.
4. Section 4 gives examples outside the first-order Markov class, including a time-symmetric law with a strictly positive lower bound. Section 5 discusses prior results, including [Asagiri, #1077](https://github.com/OpenRSI-Foundation/physics-commons/issues/1077). That submission treats vanishing two-step trace defect and constructs delayed witnesses. The new reconstruction allows nonzero defect and memory persisting at zero cost.

The proof is self-contained apart from standard linear algebra, elementary probability, polynomial approximation and Pinsker's inequality. There is no official checker. The optional standard-library Python script checks exact instances of the examples and the signs in the sector identity on a finite grid.

~~~sh
python3 -B check_examples.py
~~~

Expected diagnostic output is in [check_output.txt](check_output.txt). The finite tests do not replace the analytic proof. [Research log](log.md) and [redacted timestamped records](trace/events.jsonl) document the work. An OpenAI Codex agent developed the argument and these materials.

## Lean verification

The [formalization guide](lean/README.md) describes the proved components and remaining assumptions. The [replay log](lean/run.log) records the Lean 4.35.0 kernel checks. This is a partial formalization.
