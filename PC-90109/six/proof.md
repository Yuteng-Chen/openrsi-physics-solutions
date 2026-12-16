# A six-photon entanglement test for the five-mode Fourier device

This is a restricted result for [PC-90109](https://github.com/OpenRSI-Foundation/physics-commons/issues/1237). We use the interferometer of [Pioge, Cerf and Novo, Section V](https://arxiv.org/abs/2612.04308). Their entangled input and its success probability are prior results. Here we bound the entire class of states separable across the auxiliary photon versus the other five. We allow an arbitrary finite dimension for the internal Hilbert space.

## Statement

Put $\zeta=\exp(2\pi i/5)$. Define $G=V^*V$ using the six columns
$$
 v_0=(1,0)^T,\qquad v_{j+1}=(\sqrt t,\zeta^j)^T,\quad j=0,\ldots,4,\qquad t\ge0.
$$
Take any complex diagonal $D$ and nonnegative diagonal $\Delta$, and set $H=D^*GD+\Delta$. For the optical interpretation also require $H\preceq I$.

1. For any internal density matrix separable across $0\mid12345$, the probability of all six photons entering the designated output subset is at most $\operatorname{per}H$. This permits entanglement among the five ring photons.
2. For every correlation matrix $S$,
$$
 \operatorname{per}H-\operatorname{per}(H\circ S)
 \ \ge\ 2t^5|\det D|^2\left(1-\prod_{j=1}^5|S_{0j}|^2\right).
$$
Thus for positive $t$ and invertible $D$ a pure product input attains the reference probability only if all internal rays coincide.

For $0\le t\le1$ and $D=\operatorname{diag}(\sqrt{1-t},1/\sqrt5,\ldots,1/\sqrt5)$ with $\Delta=0$, the two rows of $VD$ are orthonormal. They are the auxiliary beam-splitter output and the first nonconstant Fourier output, up to phases. The identical-photon probability is $(1-t)120(1+6t^5)/5^5$ as in (56) of the cited paper. At $t=1/2$ their (70) gives ratio $20/19$ for an entangled input. Our theorem implies that any enhancement on this device requires entanglement across the specified cut, regardless of internal dimension. It does not test all bipartitions, and it leaves open general five- and six-photon interferometers.

## Permutation operators and a fixed internal state

For a Hermitian matrix $K$ on occupied ports write
$$
 M(K)=\sum_\pi \left(\prod_i K_{i,\pi(i)}\right) U_\pi,\qquad
 U_\pi |b_1,\dots,b_k\rangle=|b_{\pi(1)},\dots,b_{\pi(k)}\rangle .
$$
Each term pairs with its adjoint. Squaring the symmetrized input amplitude after projection onto the selected output subspace gives $\mathrm{Tr}(\rho M(K))$. Indeed the two sums over assignments of occupied ports to particle slots have the same term for each relative permutation, with the $k!$ repetitions canceled by normalization since the input spatial labels are orthogonal. On a product with Gram matrix $S$ the expectation is $\operatorname{per}(K\circ S)$ by expansion. The fully identical input gives $\operatorname{per}K$.

For a pure tensor across the specified cut choose a common internal basis in which the pole photon has label zero. This choice leaves $M$ invariant under the common unitary. Compress to the span of words with that fixed pole label. Permutations preserve the counts of every label. In a sector with $m$ zero labels one need only check words with the other labels **all distinct**. To see this, split every repeated nonzero label into as many named copies as occurrences. Send each word to the normalized equal sum of all distinct refinements. The supports are disjoint, and this isometry intertwines permutations before compression and the pole constraint. It works for arbitrary superpositions, including those entangled on the remaining ports. Only the all-zero sector is omitted, since its scalar expectation is exactly the permanent. Without a pole the identical argument splitting all labels reduces to the full permutation representation on words with distinct labels.

For all six ports the certificate below bounds the compression of $M(G)$ in each checked block by $(\operatorname{per}G-2t^5) I$. The all-zero component of a pure product has squared modulus $\prod_{j>0}|S_{0j}|^2$. The claimed gap follows for $G$. Convex combinations establish the bound on separable mixed inputs.

## Extension to every nonnegative diagonal addition

Expanding the permutation formula gives
$$
 M(H)=\sum_{J\subseteq\{0,\dots,5\}}\left(\prod_{i\in J}|D_{ii}|^2\right)
 \left(\prod_{i\notin J}\Delta_{ii}\right)M(G[J])\otimes I_{J^c}.
$$
Outside $J$ each selected diagonal term fixes its site. The same expansion holds for the permanent with each $M$ replaced by the corresponding permanent. Every proper subset containing the pole inherits separability at the pole. Subsets without the pole require the full unrestricted operator bound, since the remaining ring state may be entangled. All nontrivial proper subsets are separately checked below with zero gap. The empty and singleton cases are identities. All coefficients are nonnegative, so retaining the full-set gap proves both assertions.

## Integer verification

Run **verify6.py** with NumPy and python-flint and with assertions enabled. No floating-point eigensolver enters this certificate.

For each subset up to cyclic rotation of the ring, form the polynomial operator difference between the permanent times identity and the appropriate permutation block, subtracting $2t^5 I$ on the full six-site nonconstant blocks. The coefficients are in $\mathbb Z[z]/(z^5-1)$ evaluated at $z=\zeta$. A transition from ring point $i$ to $j$ contributes $t+z^{j-i}$. A nonfixed pole supplies two factors of $\sqrt t$, entered once as $t$. The full permanent is checked to be $120+720t^5$. The word matrix is assembled exactly by counting permutations. Rotating all ring sites changes no pair differences.

Two rational congruences reduce the checks to symmetric integer matrices.

* For a small block with coefficient entry $f=\sum_{\ell=0}^4 f_\ell\zeta^\ell$, use the four basis elements $1,\zeta,\zeta^2,\zeta^3$ and the field trace. The entry at basis indices $i,j$ is $\mathrm{Tr}_{\mathbb Q(\zeta)/\mathbb Q}(\zeta^{j-i}f)=5f_{i-j\bmod 5}-\sum f_\ell$. This matrix is congruent to the direct sum over the four embeddings, since the embedding matrix is an invertible Vandermonde matrix. Its positivity suffices for the desired embedding.
* For a large block the site set contains the whole ring. Multiplication by $a=1,2,3,4$ on ring indices modulo five acts by permuting words. On each four-word orbit of a word $b$ use columns $\sum_a\zeta^{ka}e_{a b}$ for $k=0,1,2,3$. They are invertible by the same Vandermonde argument. Singleton orbits are unchanged. The code checks the orbit sizes and that each transformed entry is an integer, by equality of the coefficients at powers 1 through 4. Conjugating the left basis reverses exponents. No positivity inference is drawn from a numerical approximation.

On each consecutive pair $(a,b),(c,d)$ of rational knots in the script substitute $t=(a+cx)/(b+dx)$ and multiply by $(b+dx)^5$. The knots begin at zero and end at infinity. The script checks every matrix coefficient in powers of $x$ for positive semidefiniteness, which suffices on $x\ge0$ and by continuity at finite endpoints. For real symmetric $B$ the coefficients of $\det(xI+B)$ are all nonnegative exactly when $B\succeq0$, since a negative eigenvalue produces a positive root. FLINT computes the characteristic polynomial of $-B$ over the integers. Identical coefficient weight vectors within each block are reused.

Before FLINT, each permutation weight coefficient is bounded by $2^5$ and the sum involves at most $720$ terms twice, plus the gap 2. The large congruence sums at most 16 shifts and subtracts two coefficients. The small one uses at most ten times the initial bound. The code checks a bound of two million for transformed entries and ten million for substitution weights. All six-term dot products therefore fit signed 64-bit integers. No modular overflow is needed for the argument.

The run covers 26 blocks and 671 distinct within-block weight vectors, including identically zero matrices. Of these blocks five are the nonconstant six-site blocks with dimensions 120, 120, 60, 20 and 5. See **check.log** for the complete list.
