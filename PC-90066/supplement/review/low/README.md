# PC-90066 · Independent review of the low-rank search

15 December 2026 UTC. This review concerns the three searches with at most 18 relations, including the identity. I found no defect changing their stated restricted negative result. I examined the CUDA source and archived output, then used an independent CPU implementation. No GPU job was run for this review.

## Reproduce

Use Python 3.10 or newer with assertions enabled. Run both scripts with the directory containing the original low-rank scan.cu as their argument. The scripts use the standard library and import no archive code.

~~~sh
python3 -B audit.py ../../cayley
python3 -B generation.py ../../cayley
~~~

The recorded outputs are audit.log and generation.log. The scripts give these checks.

* Across 1,644 noncontrol tables, the worker assignment, per-table mask and system counts, flag counts and control signs agree. The totals are 12,504,788 masks and 247,521,475,107 attempted systems. The three CUDA source files agree byte for byte.
* The independent solver uses primitive integer row elimination, rational substitution and integer square-root enclosures at scale $10^{26}$. It replayed every mask for all 492 tables of rank at most five, or 17,010 systems, matching nonsingular and PSD counts. It separately recomputed all 2,299 systems on the 30 flagged masks, including complements. The distinct refusal counts add to 223. Although each table logs only its first eight flags, every mask identified here has a refusal on its own side or its complement. Closing these pairs gives exactly the full flag counts. Every repaired indefinite lower bound exceeds its complementary theta optimum. The control has a strict witness below 28.
* Enumerating invariant factors by order gives 199 abelian types. The 161 low-rank full partitions and 706 extra partitions were reconstructed using integer Ramanujan sums and explicit orbit traversal. The supplied 918 nonabelian multiplication tables pass group-law checks. Recomputing rational conjugacy orbits and testing their eigenvalue multiplication identities confirms coverage of all 655 low-rank types through 430 tables. For the 347 selected primitive actions among 999 entries, a separate unordered-pair orbit traversal and product checks confirm the retained tables. These tests rely on the supplied catalogue and do not certify its external completeness.

## Mathematical and implementation checks

The disjoint relations span a symmetric commutative matrix algebra. Its orthogonal projection averages entries by relation and replaces each joint-space compression by its normalized trace times the identity, discarding the off-block terms, giving the complementary theta linear program. Independent spectral columns exclude lineality in every sign cell. Along an unbounded direction the sum of square roots diverges. Concavity thus permits descent to a vertex. For PSD fits the Schur-product inequality $I\succeq\vartheta F/n$ bounds the largest eigenvalue. Combining this with trace $n$ proves the PSD cost lower bound. These arguments depend on the stated class-constant, real, diagonal-one fit and score.

For each mask of size $k$ there are $\binom r k$ row choices. The largest per-mask count is 48,620. The mask and row lists fit the allocated 65,536 slots and mask indices fit 131,072 slots. The one-based first-set-bit operation correctly skips the identity column. Worker partitioning starts after the control. Complementing a mask exchanges the fitting and theta roles.

For narrow elimination the largest product difference is at most $2(2^{31}-1)^2<2^{63}$. The pre-subtraction guard in back substitution leaves room for another product of magnitude at most $(2^{31}-1)^2$. Each division uses a nonzero pivot. Re-multiplying a truncated quotient by its divisor cannot exceed the dividend magnitude. For wide arithmetic, a product difference is at most $2^{121}$ and even 18 products sum to less than $2^{125}$. The later spectral and trace sums fit signed 128 bits under the recorded bounds. Widening restarts the calculation. A refusal reaches the CPU repair path. Directed rounding lowers the indefinite score and raises the PSD objective. Their nonnegative binary64 bit patterns have the ordering used by the atomic extrema.

The archive records aggregate GPU results. Outside the replayed subsets, coverage of individual active systems depends on the reviewed kernel and recorded execution. This review gives no unrestricted capacity bound, no certification of a different fitting criterion and no full CPU replay of the GPU enumeration.
