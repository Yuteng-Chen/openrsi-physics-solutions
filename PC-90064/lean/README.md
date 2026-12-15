# PC-90064 · Second review and Lean verification

**Verdict.** Lean 4.35.0 checked all 29 theorem declarations in [Main.lean](Main.lean) with warnings treated as errors. The file imports only Std. The axiom report for each declaration is a subset of `propext`, `Classical.choice` and `Quot.sound`. See [run.log](run.log). This is a partial formalization of the mathematical argument. The full probabilistic and analytic theorems still require human review.

The [revised manuscript](../proof.md) incorporates the one-letter correction below. The review uses the deterministic observation, common fixed alphabet, fixed positive time step and finite exact realization assumptions of the [official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009).

## One correction to the exposition

The previous Section 1 said the one-letter columns have disjoint supports. As defined, they all have a positive entry in the empty row. The precise statement is that **their restrictions to nonempty rows have disjoint supports**. Their one-letter minor is diagonal with diagonal entries equal to the positive active-label probabilities. This proves independence and leaves the depth bound unchanged. The Lean theorem oneLetterIndependent verifies the corrected argument using that minor alone. I found no other defect affecting the claims on this read.

## Reproduction

Run the following from this directory in the workspace.

~~~sh
python3 -B replay.py /path/to/lean
~~~

With Lean 4.35.0 on PATH, use `python3 -B replay.py`. For a direct standalone check run `lean -DwarningAsError=true Main.lean`. The replay also checks that the axiom report count matches the requested declarations and rejects any unexpected dependency. It uses only the Python standard library. The proofs operate over arbitrary linearly ordered commutative rings through the interfaces in Lean.Grind, with an ordered field used for the final diagonal similarity. They do not use a finite grid of numerical instances.

## What has been checked by Lean

| Manuscript component | Main declarations and exact boundary |
| --- | --- |
| Active rank and basis depth | oneLetterIndependent proves the coordinate relation on a positive diagonal minor. basisDepth derives the bound $r-d+1$ from monotonicity, the initial dimension and strict growth below final rank. Invariance under prepending is the mathematical reason for the strict growth hypothesis. |
| Gram control | gramError gives the two-sided bound for arbitrary finite lists of signed coefficients with pointwise majorants. gramResidual gives the squared bound $\varepsilon M^2$ when the target quadratic expression is zero and the sum of majorants is at most $M=1+K$. No symmetry or positivity of the target Gram array is needed in this algebra. |
| Reversed-prefix expansion | prefixExpansion derives the full recursion on arbitrary lists from self-adjointness, right additivity and the one-step word and residual recursions. The accumulator prepends the current letter to the already reversed prefix. Start it empty and use $Tv=v$. |
| Error propagation | linearGrowth and linearWindow prove the linear estimate. quadraticWindow proves the second estimate for all lengths, with the factor two cleared. Take $z=\sqrt\varepsilon$, $B=dK(1+K)$, $A=dK^2(1+K)$, and F and G equal to the norms in Section 1. The local hypothesis is the layer estimate $P_i\le A\varepsilon+F_{i+1}G_{L-1-i}$, required only for $i<L$. The passage from pointwise sums to these norm estimates remains analytic. |
| Two-dimensional reconstruction | simultaneousSector starts with forward and transposed block maps preserving the whole sectors. It proves nonnegativity of twice each transformed coordinate for all four sign pairs, uniformly in the block entries. Its assumptions permit one slope equal to zero if the other is positive. Converting a geometric cone to sector coordinates remains outside Lean. |
| Higher conditional ranks | alignedCombination proves the incoming alignment from vanishing two-by-two minors. factorPairing gives the denominator-cleared proportionality. positiveAligned handles the case of one such index space. positiveCrossBlock handles two higher-rank spaces from their alignments, positive denominators, nonnegative coordinates of the two reference vectors and the scalar cross-flux test. |
| Stationary support and generator | strictSupport derives coordinatewise positivity from fixedness, nonnegative dynamics, masked recursion and detection of every coordinate by some word. detailedBalance proves the zero row sums, nonnegative off-diagonal rates and reciprocal stationary fluxes after diagonal similarity. The weights are $v_i^2$, with normalization supplied by the unit vector in the manuscript. |

## Further checks by mathematical review

- The central labels in two nonempty words overlap in exactly one frame. The short Gram entries use at most $2k+1$ frames. Empty words and inactive letters cause no extra summands. Summing the coordinate bound over suffixes uses only the total probability of the fixed past event.
- For a fixed prefix length $i$, the map $(b,u)\mapsto bu$ enumerates all words of length $i+1$ exactly once. The sum of the other residuals uses one free letter and all suffixes of length $L-1-i$. This explains the single factor $d$ in the first term, and the two factors of $B$ in the quadratic contribution. Summing the pointwise absolute values before Cauchy–Schwarz avoids an alphabet-size factor exponential in the block length.
- The path divergence to the arithmetic companion is bounded by one quarter of the entropy production times elapsed time. Pinsker therefore gives $\sqrt{m\Delta\sigma/8}$. This uses reciprocal support. Taking the infimum and then the tolerance limit gives the stated lower bound.
- The exact microscopic transition matrix has no zero eigenvalue. Its characteristic polynomial annihilates the limiting self-adjoint transition via the past/future matrix elements at all integer gaps, including zero because the labels are deterministic. Mixing gives a simple fixed vector. Positive real powers of the reversible sampled contractions admit uniform polynomial approximation on the closed unit interval, and zero elapsed time is the identity. This justifies the cone construction without a uniform bound on hidden rates.
- The principal generator block on any proper active label is strictly negative definite because the sole null vector has support outside that label. For rank-one incoming ranges this makes the factorization denominator strictly positive. Between distinct labels the generator block preserves the cones by the right derivative at zero. These facts justify the algebraic assumptions of the high-rank lemmas.
- For the two-copy example the mean-zero eigenvalue of the lag-$j$ label kernel is $e^{-bj\Delta}(1+e^{-cj\Delta})/2$. For the four-cycle the sign is supported on the two conjugate modes with eigenvalues $(-\pi\pm2\pi i/3)/\Delta$. The two trace defects have opposite strict signs, distinguishing both examples from the equality restriction in [#1077](https://github.com/OpenRSI-Foundation/physics-commons/issues/1077).

The Lean file does not formalize the construction of the Hankel or Hilbert spaces, the Markov conditioning arguments, analytic norm inequalities, entropy and information inequalities, limits, spectral calculus, cone classification, eigenbasis existence, the example calculations or the final composition into Theorems 1–3. The unrestricted implication for the remaining higher-rank profiles stays open.
