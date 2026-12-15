# Work log, 15 December 2026 UTC

- 14:01:34–14:02:17. Checked the Commons catalogue and live snapshot. Selected PC-90066 in [proposal #1012](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012). Retrieved [Li 2612.15316v1](https://arxiv.org/abs/2612.15316v1), PDF SHA-256 412e380ab3e197ceea460693d230ccf0db3ea176c647aafbdcec32c687241e95.
- 14:02:21–14:05:39. Inspected the proposal, [Cala](https://doi.org/10.5281/zenodo.24796101), Li's factorization and an earlier internal numerical attempt on four deletions. Considered graph extensions, strongly regular parameters and alternative factorizations. Found the trace-square-root lower barrier for scalar factors. Chose a rigorous exclusion of a proposed route.
- 14:05:48–14:06:15. Brief unrelated mathematical cross-check for a separate project task.
- 14:06:15–14:07:33. Tried a three-parameter dual family. Some cases lacked the needed margin. Moved to integer edgewise dual certificates.
- 14:08:00–14:09:21. Computed exact finite-field reflection orbits. An initial proposed list of fourteen sample deletions did not cover all rooted classes by the rerooting test. Replaced it by all 34 rooted representatives and regenerated dual coefficients. Derived a uniform rational spectral lower bound exceeding 27.1.
- 14:09:47–14:10:52. Verified integer positive definiteness and all deletion coverage. Extended the obstruction through Schatten inequalities and subadditive singular-value sums to arbitrary powers with matrix coefficients through p=4.
- 14:11:06–14:12:31. Drafted the proof and repeated verification. A public issue search returned only #1012. No priority claim follows from this check.
- 14:12:34–14:13. The collaborating lead agent proposed retaining the 86 identical summands as a second estimate and applying the power mean on rank 22. Checked and incorporated this extension to every finite p at least one. Repeated exact verification.

This is an AI-assisted technical result. No posting or account actions were performed. Timestamped tool records were kept separately for review and redaction.

## Correction after the Lean audit

On 15 December 2026, during the second review, the earlier exponent $1/q$ in the per-use conclusion was found to be incorrect for $p>1$. The revised derivation uses $p/q=p+1$. The proof now has separate estimates for $p\le12$ and $p>12$. The large-p estimate uses both $M(2)$ and $M(2P)$. The [Lean audit](lean/README.md) includes the new two-pivot estimate and the final logarithmic exponent calculation. No statement about excluding other fits or improving the known minimum order is made.

## Additional work, 15 December 2026 UTC

Computed the two tangent nullities at all 34 representatives and checked them again via a different prime and Schur elimination. Investigated the three-point spectral pencil on strongly regular graphs. Numerical tests suggested the four dual inequalities. The proof uses exact interval arithmetic and the independent implementation checks with Arb. A separate CPU search of Hamming and Johnson product schemes recovered the known 112-point example and found no improvements. Repeated the search on a second architecture and compared the complete outputs bytewise. See [SRGs](srg/theorem.md), [local rigidity](tangent/rigidity.md) and [search](search/method.md) for commands and limits. These logs are summaries and reproducibility artifacts, not a complete session export.
