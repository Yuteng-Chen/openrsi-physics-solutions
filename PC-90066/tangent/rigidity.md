# Local rigidity under independent edge perturbations

This supplement to the [four-deletion result](../proof.md) allows different coefficients on every individual edge. Unlike the global edge-pattern obstruction, the conclusion here is **local**.

Let $A$ be the adjacency matrix of any of the 108-vertex graphs obtained by deleting four vertices, and $F=I-A/2$. For any fixed $j,m\ge1$, put $W=F^{\otimes j}\otimes I_m$. Consider all Hermitian block matrices $L$ on the strong power, with diagonal blocks $I_m$ and with zero blocks on distinct nonadjacent pairs. Let $\mathcal O$ consist of the conjugates of $W$ by arbitrary block-diagonal unitaries.

**Theorem.** In a neighborhood of $\mathcal O$ the only such matrices of rank at most $22^j m$ are in $\mathcal O$. For each fixed $0<q<1$, $\operatorname{Tr}|L|^q$ has a strict local minimum modulo $\mathcal O$ there. The neighborhoods need not be uniform in $j,m,q$.

In particular the spectral lower bound on the cost of a factorization remains valid in a neighborhood even if edge blocks vary individually, subject to Hermiticity and the fixed diagonal. For $q=p/(p+1)$ the same stack estimate as in the [main proof](../proof.md) bounds the per-use cost below by $108(L_q/108)^{p/q}$ where $L_q=\operatorname{Tr}|F|^q$. The rank-22 power mean there gives $L_q\ge108(L_{1/2}/108)^{2(1-q)}$, so this exceeds 27.1. This does not exclude distant fits. The strict local minimality and rank statements are stronger than persistence of a numerical gap by continuity.

## 1. Single-coordinate tangent space

All linear calculations in this paragraph are over the complex numbers. Put $P$ equal to the orthogonal projection onto $\ker F$. Let $V$ consist of matrices supported on the diagonal and edges. We show
$$
 \{E\in V:PEP=0\}=\{D F+F D':D,D'\text{ diagonal}\}. \tag{1}
$$
Both summands on the right satisfy the constraint. Subtracting a left diagonal multiple of $F$ allows us to assume that $E$ has zero diagonal. Split $E$ into symmetric and skew-symmetric parts under **transpose**, since $P$ is real symmetric. For a real basis matrix $K$ of the nullspace the constraints are $K^t E K=0$. The unknowns in each part are one scalar per unordered edge. The coefficient for edge $il$ at pair $ab$ is
$$ K_{ia}K_{lb}\ \pm\ K_{la}K_{ib}. $$
Use $a\le b$ for the plus sign and $a<b$ for the minus sign. For every representative the two nullities are respectively zero and 107. The latter is exhausted by $DF-FD$, since the graph is connected. Indeed every two nonadjacent vertices have at least six surviving common neighbors. This proves (1).

Here are exact details behind the rank claims. The [program](verify_tangent.py) computes modulo 101 and independently by Schur elimination modulo 1009. In each case it checks $\operatorname{rank}(2F)=22$ and verifies 86 independent null vectors. Rank 22 in characteristic zero follows from the main proof. A pivot minor invertible modulo the prime is invertible over the localization of the integers at that prime. Solving on these pivots gives a rational kernel basis reducing to a basis over the finite field. The computed basis may differ by an invertible change, which preserves the tested nullities. Each modular rank thus lower bounds the complex rank. The above 107 independent commutator directions give the reverse bound. For the second test the basis is identity on the nonpivot set. An edge with both endpoints in that set has a single unit coefficient, so its variable and constraint can be removed together. The [direct](direct.log) and [Schur](schur.log) outputs agree. Coverage of all deletions uses [the original orbit proof](../orbits.py) and [dual data](../dual.json).

## 2. Tensor powers

Write $U=\{DF\}$ and $V'=\{FD\}$ for diagonal $D$. On $V$, the kernel of $E\mapsto EP$ is exactly $U$. Indeed the condition can be tested one row at a time. For a single row subtract its diagonal multiple of the matching row of $F$. By (1) the resulting zero-diagonal matrix is skew-symmetric, and a skew matrix supported on a single row is zero. Similarly $PE=0$ defines $V'$. Their intersection is $\mathbb C F$ by connectedness.

Let $P_j$ project onto the kernel of $F^{\otimes j}$. The supported space is $V^{\otimes j}$. If $P_j E P_j=0$, compressing on both sides by $P$ at the same coordinate shows that $E\in(U+V')^{\otimes j}$ by (1). In detail the map at that coordinate is $D\mapsto PDP$ tensored with identities on the other matrix spaces. Its kernel restricts that factor to $U+V'$. Now split each such factor as
$$ \mathbb C F\oplus U_0\oplus V'_0 $$
using complements to the common line. Left multiplication by $P$ in coordinate $i$ kills all but $U_0$ in that position and is injective on $U_0$. Right multiplication in a different coordinate $l$ kills all but $V'_0$ there and is injective on it. This two-sided compression vanishes, so every component mixing the two types is zero. Consequently $E\in U^{\otimes j}+(V')^{\otimes j}$, precisely the left and right diagonal multiples of $F^{\otimes j}$.

Tensor with the full $m$-by-$m$ matrix space, applying the same argument to each block entry. The zero block-diagonal condition gives $E=[D,W]$ with block-diagonal $D$. For Hermitian $E$ one can replace $D$ by $(D-D^*)/2$. Thus the supported Hermitian directions with zero block diagonal killed by compression onto $\ker W$ are exactly the tangent directions to the unitary orbit.

## 3. From tangents to a strict minimum

Take a nearest point of the compact orbit in Frobenius norm and conjugate it to $W$. Write the transformed matrix as $W+E$ with $d=\|E\|_F$. Differentiating squared distance along the orbit shows $E$ is orthogonal to every orbit tangent in the real Frobenius inner product. On that orthogonal complement in the admissible direction space, compression to $\ker W$ is injective by Section 2. Compactness of its unit sphere yields $\|E_{00}\|_{\rm op}\ge c d$ for some $c>0$ (the zero-dimensional case is vacuous).

In range/kernel coordinates write the top left block of $W+E$ as $B$, the off-diagonal as $C$ and the bottom block as $E_{00}$. The inverse of $B$ is uniformly bounded for small $d$. The Schur complement $E_{00}-C^*B^{-1}C$ has operator norm at least $cd-O(d^2)$. Left and right block eliminations to diagonal form have norms at most $1+O(d)$. The singular values of $B$ stay bounded below while the Schur block tends to zero. By the singular value product inequality $s_i(LMR)\le\|L\|\|R\|s_i(M)$, the first singular value beyond $\operatorname{rank}W$ is at least $c'd$ for sufficiently small positive $d$. This proves rank rigidity. Each previously nonzero singular value changes by at most $d$, so their total change after taking $q$th powers is bounded below by $-C_q d$. The extra singular value adds at least $(c'd)^q$, which dominates that loss for fixed $q<1$. This proves the claim.

To reproduce, install NumPy 2 and python-flint 0.9.0 and run these commands in this directory. Run the parent verifier separately to check coverage.

~~~sh
python3 -B verify_tangent.py
python3 -B verify_tangent.py --schur
~~~
