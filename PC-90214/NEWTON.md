# Independent finite check using terminal slices

This check starts with the path equation in the proof's **terminal test** note. It shares its prefix-space argument. It does not rederive the word reduction or the original small cases. Run `python newton.py 18` with python-flint 0.9.0 and CPython 3.12. No inputs or network are needed. The largest path parameter of 18 corresponds to range 23.

Let $a$ be a putative solution of $U_m a=-\lambda S_m a$ with $\lambda\ne 0$ and $z\notin\{0,-1\}$. Words indicating incompatible neighbors stand for zero entries. Define $A(u)=a(u00),B(u)=a(u10),C(u)=a(u01)$ for paths $u$ of length $m-2$. Use the pair of vectors
$$
F_1=(1+z)(A+zB)+zC,\qquad
F_2(v)=A(v0)+zA(v1)+(1+z)B(v0).
$$
Write $F(a)$ for their concatenation. The relation $t(w0)+zt(w1)=0$ for $t=T_m a$ and $w=u0$ gives $T_{m-2} F_1=0$. For $w=v1$ the same relation gives $T_{m-3}$ applied to
$$
(A+zC)(v0)+z(A+zC)(v1)
$$
equal to zero. These transfer matrices are invertible for nonzero $z$. Substituting $F_1=0$ in the latter expression gives $-z F_2(v)$ because $B(v1)=0$. Thus $F(a)=0$.

The slice of the pencil on $p01$ gives $a=-\lambda S_{m-2}(A+zB)$. Indeed forcing the last input bit to zero leaves the penultimate bit with both choices when legal. Substituting $F_1=0$ gives $a=\lambda z S_{m-2}C/(1+z)$. Hence the stacked polynomial map
$$
L(a)=(F(a), F(S_{m-2}C))
$$
must vanish on a solution. It suffices to prove injectivity on the prefix space. This test avoids computing $H$ and $K$ from the main verifier.

## Implementation and all-activity rank proof

The list of paths appends either 0 to a shorter path or 01 to a path shortened by two. To apply $T_n$, the output ending in 0 uses $T_{n-1}$ on the two input slices combined with weights $1,z$. The output ending in 01 forces the final input bit to zero and uses $T_{n-2}$ on the remaining two slices combined with weights $1,z$. The base cases have zero or one site. This implements disjointness directly.

Let $G$ be a matrix whose columns span a space containing the necessary prefix space after every specialization. Starting with the same generators in dimensions zero and one, use the two right-end projections of $S$ and perform integer polynomial column operations. Divide out the content polynomial of each column, allowing the span to grow at its roots. Select the earliest nonzero entry of the **constant coefficient** vector of the resulting column. When two columns share this pivot, retain one of smaller maximum degree and cancel the other's constant pivot by an invertible constant linear combination. The maximum degree of the moving column does not increase. Each cancellation either lowers it, moves the first nonzero constant entry forward, or gives the zero vector. This establishes termination and preserves the required inclusion.

Let $D=LG$. To prove injectivity on the specialized span of $G$, it suffices that $\operatorname{rank}D=\operatorname{rank}G$, since $\ker G\subseteq\ker D$. A modular heuristic selects square submatrices of $D$ with all columns. For any such submatrix, the sum $d$ of column degree maxima bounds its determinant degree. The code evaluates the determinant over the integers at $0,\ldots,d$ and reconstructs the polynomial using finite differences in the falling factorial basis. These determinants are exact. The modular selections contribute no rank assumptions.

Where at least one determinant is nonzero, both matrices have full column rank. Remove factors $z$ and $z+1$ from the polynomial gcd of the selected determinants. For each remaining irreducible factor $f$, compare ranks over $K=\mathbb Q[z]/(f)$. The verifier expands each column and all its multiples by the power basis of $K$ into rational coordinates. The rational rank divided by $\deg f$ equals the rank over $K$. Equality of the two ranks therefore proves injectivity at all complex roots of $f$, even when the generators themselves lose rank. Every length must pass independently. This argument has no uniform cutoff.

## Additional range

A subsequent run of the same script with `python newton.py 19` is recorded in `extension.log`. At $m=19$ (range 24), the residual factors are $z+2$ and $2z+1$. The respective ranks of $(G,D)$ are $(29,29)$ and $(33,33)$. The rank equality at both residual roots proves the extra length. This last length also falls within the diagonal check based on word polynomials. The separate original verifier was run through $m=18$.
