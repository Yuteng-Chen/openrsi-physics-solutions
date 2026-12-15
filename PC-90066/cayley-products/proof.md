# When correlated edge weights cannot lower the cost of a strong product

**Yuteng Chen · Nanyang Technological University · PC-90066**

## 1. Question and theorem

For a finite simple graph $G$ on $n$ vertices, take a real linear space $V$ with basis $A_0=I,A_1,\ldots,A_m$. The remaining matrices are real symmetric, hollow and supported on edges. Assume the matrices commute. Write $V_{\mathbb C}$ for the complex span. Every element has a constant diagonal, denoted by $d$. Define
$$
 L(F)=\operatorname{Tr}|F|^{1/2}=\sum_i\sqrt{\sigma_i(F)},\qquad
 \mu(V)=\inf_{F\in V,\ d(F)=1} L(F),\qquad
 \kappa(V)=\mu(V)^2/n.
$$
Here $|F|=(F^*F)^{1/2}$. For a real symmetric fit the singular values are the absolute eigenvalues. In a strong graph product, two distinct tuples are adjacent when each coordinate is either equal or adjacent. The products of the indicated basis matrices therefore span a fitting space on that graph.

**Theorem.** For any finite nonempty list of such spaces, the infimum of $L$ over unit-diagonal matrices in the complexified tensor space equals $\prod_j\mu(V_j)$. In particular
$$
 \kappa\left(\bigotimes_j V_j\right)=\prod_j\kappa(V_j).
$$
The coefficient of each basis tuple can be chosen independently, subject only to the identity tuple having coefficient one. For example, for two affine spaces one may use
$$
 I\otimes I+x A\otimes I+y I\otimes D+z A\otimes D
$$
even when $z\ne xy$. The proof does not require regularity or a group action.

## 2. Slicing proof

First take $B\in V_{\mathbb C}$ and put $b=d(B)$. Then
$$
 L(B)\ \ge\ \mu(V)\sqrt{|b|}.
$$
For $b=0$ this follows from nonnegativity. Otherwise divide by $b$ before taking the entrywise real part. A common **real orthogonal** eigenbasis diagonalizes the whole complex span. In that basis the new real fit has eigenvalues $\operatorname{Re}(\lambda_i(B)/b)$ and diagonal one in the vertex basis. Taking real parts can only decrease each modulus. This proves the inequality, including for complex coefficients.

Use induction, in the stronger form $L(F)\ge\sqrt{|d(F)|}\prod_j\mu(V_j)$. The single-space case was just proved. Write
$$
 F=\sum_{a=0}^{m_1} A_a\otimes B_a,\qquad B_a\in\left(\bigotimes_{j>1}V_j\right)_{\mathbb C}
$$
using the first basis. Simultaneously diagonalize the tail in a tensor product of real orthonormal eigenbases. Let $b_a(y)$ be the eigenvalue of $B_a$ at tail vector $y$, listing all vectors with multiplicity. After reordering, $F$ is a direct sum of the slices $\sum_a b_a(y)A_a$. The vertex diagonal of each slice is $b_0(y)$, which can vary or vanish. Additivity of $L$ on orthogonal direct sums gives
$$
 L(F)\ge \mu(V_1)\sum_y\sqrt{|b_0(y)|}
      =\mu(V_1)L(B_0)
      \ge\sqrt{|d(F)|}\prod_j\mu(V_j).
$$
The last step uses $d(B_0)=d(F)$ because the other first-coordinate basis matrices are hollow. For the reverse inequality tensor real unit-diagonal fits approaching their separate infima. Singular values multiply pairwise, hence so does $L$. The real and complex infima agree, and division by the product order gives the cost identity.

**Extension to other trace powers.** For any fixed real $q>0$, replace $L$ by $\operatorname{Tr}|F|^q$ and define $\mu_q$ by the same real infimum. The first inequality then has factor $|b|^q$, since $|\operatorname{Re}z|^q\le |z|^q$. The sum of these factors over the slices is $\operatorname{Tr}|B_0|^q$, and pure tensor traces multiply as before. This proves the infimum identity for every such $q$. The computational comparison with theta below uses only $q=1/2$.

## 3. Consequences for the certificate

For Hermitian fits the scalar test of [Li, Proposition 9, (17)](https://arxiv.org/abs/2612.15316v1) has cost
$$
 L(F)\max_x (|F|^{1/2})_{xx}\ \ge\ L(F)^2/N,
$$
where $N$ is the product order. Equality holds in the Cayley application because left translations preserve the matrix, hence also its absolute value and square root, and act transitively. The same argument applies to products via coordinatewise translations.

Even if a scalar matrix in this complex space is represented as $F=U^*SV$ with each column of $U,V$ of Euclidean norm at most one, Schatten Hölder gives
$$
 L(F)^2=\|F\|_{1/2}\le \|U\|_2\|S\|_1\|V\|_2\le N\|S\|_1.
$$
For completeness, apply the operator-norm product inequality to each exterior power of the three factors. This bounds every initial product of descending singular values of $F$ by the corresponding product for the three lists multiplied entrywise. Restrict to positive singular values of $F$ (all corresponding factors are positive), then take logs. The partial-sum inequalities imply the same inequality for sums of positive parts above any common threshold $t$, by maximizing over prefix lengths including zero. Integrate against $e^{t/2}/4$ over the real line to obtain the inequality for sums of square roots. Ordinary Hölder with exponents $4,2,4$ and squaring give the displayed bound. Thus changing the scalar factorization cannot evade this lower bound. This is an algebraic estimate and needs no capacity interpretation for non-Hermitian inputs.

For clarity, Lovász theta is multiplicative here. Its primal maximizes $\langle J,X\rangle$ for $X\succeq0$ of trace one with zeros on edges, where $J$ is all ones. Tensoring feasible primals gives the lower bound. The dual minimizes $t$ with $tI+Z\succeq J$, for symmetric $Z$ supported on edges. Strict primal feasibility follows from $I/n$. Tensoring these dual left sides dominates the product all-ones matrix by positivity. The new diagonal is the product of the $t$ values and any nonzero off-diagonal entry is on a strong-product edge. This proves the opposite inequality. Consequently whenever $\kappa(V_j)\ge\vartheta(G_j)$ in each factor, these scalar costs are at least the product graph's theta, at every finite length.

## 4. Application to the group catalogue

Use the [single-copy computation](../supplement/cayley/method.md) first reported in [the supplement to #1112](https://github.com/OpenRSI-Foundation/physics-commons/issues/1112#issuecomment-7741184916). Let a group of order 2 through 108 have $r$ rational conjugacy classes, counting the identity. A class consists of conjugates of powers by exponents coprime to the group order. For each factor choose any union of nonidentity classes for its connection set. These are the integral normal Cayley graphs in the sense of [Godsil and Spiga](https://arxiv.org/abs/1402.5494). Each class is inverse closed and its class sum is central in the group algebra, so the resulting relation matrices are real symmetric and commute. Distinct nonempty relations have disjoint supports.

| Group types | Allowed space in that coordinate | Coverage of connection sets |
|---|---|---|
| 816 with $r\le18$ | Identity and one matrix per selected class | All |
| 276 with $19\le r\le32$ | Identity and the full adjacency matrix | All |

Omit the zero generator for empty graphs. The recorded single-copy bounds give $\kappa\ge\vartheta$ in both rows. The theorem therefore excludes strict improvement by **any finite mixture or repetition** of these factors in the indicated tensor spaces. The 108 cutoff concerns individual factors. No bound on product order is needed. Group types can yield isomorphic graphs. The other 25 types were sampled and are excluded from this catalogue claim.

The analytic theorem is independent of the catalogue. The application depends on GAP SmallGrp and the [archived computational evidence](../supplement/README.md), including the GPU screen for 25–32 classes. The original one-copy calculation remains credited there. The [original #1112](https://github.com/OpenRSI-Foundation/physics-commons/issues/1112) concerns strongly regular graphs with a different block result and a deletion family. This argument allows several edge classes in a coordinate but treats scalar fits at $p=1$ only. Arbitrary endpoint-dependent weights, matrix blocks, larger $p$ and unrestricted capacity remain open here. It does not sharpen the [proposal's bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012).
