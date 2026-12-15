# Exact search outside the three-eigenvalue family

The [search](search.py) tests a separate route to [PC-90066](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012). It uses four CPU processes with no external dependencies. Run `python3 -B search.py 10`. The [output](results.log) was reproduced byte for byte on a second machine. This search uses no gated problem files.

**Result.** No separating certificate of the stated type was found in 519 schemes, 25,114 choices of edge relations and 620,749 distinct fit vertices counted within those choices. Counts include isomorphic repetitions. The program first recovers the known 112-point separation of [Li, Theorem 10](https://arxiv.org/abs/2612.15316v1), giving theta 28 and the fit $I-A/2$. The positive control is outside the search totals.

## Scope

Use Hamming schemes $H(d,q)$ with $2\le q\le108$, $1\le d\le6$, and Johnson schemes $J(v,d)$ with $4\le v\le15$, $2\le d\le v/2$. Take all unordered products with repetition whose vertex count is at most 108 and whose total number of relations, including the diagonal, is at most ten. In each product use every subset of the nondiagonal relations as the edge set. Test every real fitting matrix constant on each relation, using the trace square-root criterion of Li's Proposition 9. There is no assertion for unrestricted matrices or graphs.

## Spectral data

Let $M_{ij}$ be the eigenvalue of distance relation $j$ on space $i$, of multiplicity $f_i$. Relation 0 is the identity and space 0 consists of constants. On the Hamming scheme, use tensors of the constant space and its orthogonal complement on each letter set. On tensors with $i$ nonconstant positions the eigenvalues are the coefficients of $(1-z)^i(1+(q-1)z)^{d-i}$, with multiplicity $\binom di(q-1)^i$.

On the Johnson scheme take the incidence matrix $W_l$ of $d$-sets versus $l$-sets, with entry one for containment. Then
$$ A_j=\sum_{a=0}^j(-1)^{j-a}\binom{d-a}{j-a} W_{d-a}W_{d-a}^t $$
by binomial inversion on the intersection size. For completeness let $U$ lift a function to the next set size by summing over one-point deletions and $D=U^t$ lower it. On size $i$, direct counting gives $DU-UD=(v-2i)I$, so $U$ is injective below the middle level by taking inner products. The kernel of $D$ at size $i$ has dimension $\binom vi-\binom v{i-1}$. For $h$ in this kernel, $DU^b h=b(v-2i-b+1)U^{b-1}h$ by induction. At size $d$ the resulting lifted spaces are orthogonal by adjointness, and the dimensions sum to $\binom vd$. As $W_{d-a}=U^a/a!$ between the indicated levels, its product with its transpose acts by $\binom{d-i}a\binom{v-d+a-i}a$. The script uses exactly this sum. Product schemes use tensor products of the tables and multiplicities. It checks their weighted column orthogonality.

## Finite optimization

In both schemes simultaneous coordinate or ground-set permutations act transitively on each relation (for Hamming also permute letters independently per coordinate). Take the product action. Averaging a primal theta optimizer over that group preserves feasibility and objective. After multiplying by the vertex count $n$, the matrix has diagonal one, variables only on nonedge relations, and eigenvalues $L_i=1+\sum_j M_{ij}b_j\ge0$. Its objective is $L_0$. This polytope is bounded by positivity of the two-by-two minors, so enumerating all nonsingular active sets finds theta exactly.

For fits, allow the coefficients on the edge relations instead. Minimize $\sum_i f_i\sqrt{|L_i|}$. On every closed cell determined by the signs of the $L_i$ this is concave. A point not at a vertex has a line through it preserving its active equalities. Along that line the function tends to infinity at either infinite end by column independence. Intersect with the cell, cutting any infinite ends far enough out to exceed the starting value. By concavity a finite endpoint acquiring another independent equality does no worse. Iteration gives a vertex, so the other enumeration is exhaustive. The diagonal of $|F|^{1/2}$ is constant by transitivity. The test compares the square of the displayed sum divided by $n$ against theta. In fact the same expression lower bounds the cost of every contraction factorization of that fit at $p=1$ by the Schatten product inequality in the [main proof](../proof.md).

The program uses fraction-free elimination with pivoting and checks the active equations directly. With common denominator $d$ and integral eigenvalue numerators $t_i$, it bounds $10^{13}\sqrt{|t_i|}$ by integer square root and the next integer. When all nonzero magnitudes coincide the squared sum is rational and is tested directly if needed. Any unresolved comparison triggers an assertion rather than a negative conclusion.
