# A five-photon exclusion with an explicit gap

Consider the Gram matrix $G(t)$ of the following ordered columns, with $t\ge0$.

$$
u_0=(1,0)^T,\qquad
u_{1+j}=(\sqrt{t},i^j)^T,\quad 0\le j<4.
$$

For any complex diagonal $D$ and nonnegative diagonal $\Delta$, set $H=D^*G(t)D+\Delta$. For any complex correlation matrix $S$ of size five, including singular ones, we obtain

$$
\operatorname{per}H-\operatorname{per}(H\circ S)
\ \ge\
8t^4|\det D|^2
\max_{0\le p<5}\left(1-\prod_{j=0}^4|S_{pj}|^2\right).
\tag{1}
$$

In particular equality of the two permanents for $t>0$ and invertible $D$ requires $\operatorname{rank}S=1$, and this suffices. The optical probability interpretation requires $H\preceq I$, which one can arrange by scaling. The inequality itself holds without the upper bound. The family includes matrices of full support and of every rank from two to five.

[Pioge, Cerf and Novo, Sec. IV, p. 7, Eq. (26)](https://arxiv.org/pdf/2612.04308#page=7) use precisely this family with $t=\eta$, $D=\operatorname{diag}(\sqrt{1-\eta},1/2,1/2,1/2,1/2)$ and $\Delta=0$. Their entangled input in Eq. (28) gives enhancement at $\eta=5^{-1/4}$. Formula (1) rules out all product inputs throughout that optical family. Its right hand prefactor in their normalization is $\eta^4(1-\eta)/32$. Their Eq. (37) agrees with $\operatorname{per}G=24+120t^4$ after multiplication by $|\det D|^2$. This result leaves the minimum in [PC-90109](https://github.com/OpenRSI-Foundation/physics-commons/issues/1237) open for unrestricted devices.

## A compression test for any number of photons

In a finite-dimensional common internal space, index the standard tensor basis by words $a$ of length $n$. For a permutation $q$, let $(U_q)_{ab}=1$ if $a_j=b_{q(j)}$ for each $j$ and $0$ otherwise. Define

$$
W(H)=\sum_q\left(\prod_j H_{j,q(j)}\right)U_q.
$$

It is Hermitian by inversion. For $s=\bigotimes_j s_j$ with $S_{jk}=\langle s_j,s_k\rangle$, expansion gives $\langle s,W(H)s\rangle=\operatorname{per}(H\circ S)$. In the optical model this quadratic form also gives the probability for arbitrary internal tensors, by sesquilinearity, since on tensor words the cross term is the permanent of the spatial Gram restricted by equality of input and output labels. Equivalently see [Pioge et al., Appendix B, in particular Eq. (B13)](https://arxiv.org/pdf/2612.04308#page=18). The operator preserves color counts and commutes with a common unitary applied to all slots.

Fix an anchor $p$ and compress to the span of words with $a_p=0$. In each sector let the number of zeros be $m$. To upper-bound the spectrum, it suffices to use one block per $m$, on words containing $m$ zeros and one each of the labels $1,\ldots,n-m$. These words have cardinality $(n-1)!/(m-1)!$. Indeed, replace every repeated nonzero color by distinct tokens and map a coarse word to the normalized sum of its distinct refinements. Each coarse word has the same number of refinements, the product of the corresponding factorials. The sums have disjoint supports. Every permutation matching coarse words matches each refinement of one with exactly one refinement of the other, and mismatching coarse words contribute nothing. Hence the coarse compression embeds isometrically in the indicated block, even if the physical internal dimension is smaller than the number of tokens.

For $m=n$ the sole entry is $\operatorname{per}H$. If all other blocks are bounded by $(\operatorname{per}H-\gamma)I$, every unit vector $s=e_0\otimes y$ across the cut $p$ versus the rest satisfies

$$
\operatorname{per}H-\langle s,W(H)s\rangle
\ \ge\ \gamma\left(1-|\langle e_0^{\otimes(n-1)},y\rangle|^2\right).
\tag{2}
$$

Here the first displayed factor denotes slot $p$. A common change of basis puts any one-photon state at $p$ in this form. In particular, product inputs give (1) once each anchor has the stated gap. The four remaining slots in (2) may themselves be arbitrarily entangled.

## A small exact certificate

The accompanying *verify5.py* uses standard Python integer arithmetic. Run `python3 -B verify5.py`. It checks $\gamma=8t^4$ for the four nontrivial multiplicities at each of $p=0,1$ for $G(t)$. Rotation of the four ring indices preserves the Gram matrix, covering the other three anchors. It also checks the unrestricted bound $W(G(t)[I])\preceq\operatorname{per}(G(t)[I])\,I_{\rm op}$ for every nonempty proper principal submatrix. For that check it suffices to take the block with all labels distinct, by the same refinement argument with no anchor. Thus no order-four theorem or external certificate is assumed.

Every weight in the permutation sum is a Gaussian integer polynomial of degree at most four. Ring-ring factors are $t+i^{k-j}$, and a permutation moving the pole has exactly two pole-ring transitions, contributing $t$ together. For each desired slack matrix, form the realification

$$
C(t)=\begin{pmatrix}\Re B(t)&-\Im B(t)\\ \Im B(t)&\Re B(t)\end{pmatrix}
=\sum_{k=0}^4 C_k t^k.
$$

The matrix is real symmetric and is positive semidefinite exactly when the complex Hermitian slack $B(t)$ is. For consecutive pairs $(a,b),(c,d)$ in

$$
(0,1),\ (1,2),\ (2,3),\ (3,4),\ (1,1),\ (1,0)
$$

the verifier tests that all five coefficient matrices of $\sum_k C_k(a+cx)^k(b+dx)^{4-k}$ are positive semidefinite. This suffices on $x\ge0$, and $t=(a+cx)/(b+dx)$ covers all finite $t\ge0$ over the five intervals. There are 38 blocks and 950 exact tests, with real matrix orders at most 48. The test uses symmetric elimination on the upper triangle. Negative pivots fail. Zero pivots require the remaining row to vanish. At a positive pivot $p$ the next matrix is its Schur complement multiplied by $p$ and divided by the previous positive pivot, initially 1. Both factors are positive and all divisions are checked for zero remainder.

## Extensions

For any diagonal $D$, all permutation weights scale by $|\det D|^2$ under diagonal congruence. In adding $\Delta=\operatorname{diag}(\delta_j)$ expand the product over fixed points. For every subset $I$ the contribution to $W(H)$ is

$$
\left(\prod_{j\notin I}\delta_j\right)
\left(\prod_{j\in I}|D_{jj}|^2\right)
W(G(t)[I])\otimes I_{I^c}
$$

with slots put back in order. The identical scalar expansion holds for the permanent. Proper subsets have positive semidefinite slack, including the empty case with zero slack. The full subset preserves the quantitative term in (2), proving (1).

The exclusion also holds in an explicit neighborhood of each point with $t>0$ and invertible $D$. For Hermitian $H'$ with entrywise distance at most $\epsilon$ from $H$, put $L=\max_{jk}|H_{jk}|+\epsilon$. Telescoping a product of five factors gives an error at most $5L^4\epsilon$ in each permutation weight. Each $U_q$ has norm one, so the slack on every compressed block changes in operator norm by at most $1200L^4\epsilon$. Thus (1) persists for $H'$ with the prefactor reduced by this amount whenever the reduced prefactor is nonnegative. The all-zero block always has zero slack.

## A stronger conclusion for arbitrary mixed internal states

Let $P_{\rm sym}=\sum_q U_q/120$. This is the orthogonal projection onto totally symmetric tensors. A PPT mixture means a convex mixture of density matrices each of which remains positive semidefinite after partial transposition across some nontrivial bipartition, possibly a different one for each term. It includes every biseparable state, since a product across any cut remains positive under partial transpose on one side of that cut.

For the same $H$ as in (1), in every finite internal dimension and for any PPT mixture $\rho$, we obtain

$$
\operatorname{per}H-\operatorname{tr}(\rho W(H))
\ \ge\ 3t^4|\det D|^2\operatorname{tr}\!\left(\rho(I-P_{\rm sym})\right).
\tag{3}
$$

Hence **enhancement certifies genuine five-party entanglement of the internal degrees of freedom across the five input ports** in this device family. For $t>0$ and $D$ invertible, equality with the identical-photon probability among PPT mixtures occurs precisely for states supported on the symmetric subspace. This statement uses the ideal optical model of the question.

### Partial-transpose certificate

By the principal-submatrix checks and the fixed-point expansion above it suffices to prove (3) for $H=G(t)$. Write $p(t)=24+120t^4$ and let

$$
F(t)=p(t)I-W(G(t))-3t^4(I-P_{\rm sym}).
$$

For each cut $A|B$, the second verifier *allcuts5.py* supplies an operator $Q_A\succeq0$ such that

$$
F(t)-p(t)Q_A^{\Gamma_A}\succeq0,\tag{4}
$$

where $\Gamma_A$ is partial transpose on $A$ in the tensor basis. For $t$ outside $[2/5,4/5]$ one can simply use $Q_A=0$. For the middle interval the same $Q_A$ works throughout for each fixed cut. Taking the trace against a state with positive partial transpose gives (3) because $\operatorname{tr}(\rho Q_A^{\Gamma_A})=\operatorname{tr}(\rho^{\Gamma_A}Q_A)\ge0$. The bound passes to mixtures. We may choose the smaller side as $A$ since complementary partial transposes differ by full transposition. Rotation of the ring leaves just five representatives, namely $\{0\},\{1\},\{0,1\},\{1,2\},\{1,3\}$.

Here is the full construction behind the integer data. For each cut use maps $T_j$ inserting one or two copies of the **unnormalized** tensor $\Omega=\sum_\ell e_\ell\otimes e_\ell$ into the specified pairs of slots and inserting the tensor factors of their argument into the other slots in the stated order. All lists and permutations are in increasing lexicographic order, indexed from zero.

* If $A=(a)$, use permutations $J$ of $B$ at even list indices, giving twelve maps. Pair $a$ with $J_0$ and use free slots $J_1,J_2,J_3$.
* If $|A|=2$, the first group of six maps has labels $(a,r)\in A\times B$. Pair $a$ with $r$. Use the other element of $A$ first and the remaining two elements of $B$ in increasing order as the free slots.
* For the same two-element $A$, a second group of six maps uses all permutations $J$ of $B$. Pair the ordered elements of $A$ with $J_0,J_1$ respectively. The free slot is $J_2$.

In each group, *DATA* supplies Gaussian integer columns $v$ with the last entry suppressed. Append the negative sum of the entries to each. Set

$$
Q_A=\frac{1}{64^2}\sum_{\text{groups}}\sum_v L_v L_v^*,
\qquad L_v=\sum_j v_jT_j .
$$

The coefficients were found by numerical semidefinite optimization and rounding. Only the displayed exact Gram form and the integer checks enter the proof.

In fact $(T_jT_k^*)^{\Gamma_A}=U_q$ for a permutation with no dimension factor. To see this, a pair in $T_j$ equates two row indices and a pair in $T_k$ equates two column indices. Each free slot equates a row index in $T_j$ to the corresponding column index in $T_k$. Swapping the row and column indices of $A$ makes every equality a row-column match. In detail, a row pair $(a,r)$ with $a\in A$ gives $q(r)=a$, and a column pair $(b,s)$ gives $q(b)=s$. Matching free slots $(u,v)$ give $q(u)=v$ in $B$ and $q(v)=u$ in $A$. These matches account for all five slots exactly once. This is the function *diagram*. The coefficient of each permutation in $64^2 Q_A^{\Gamma_A}$ is obtained by summing $v_j\overline{v_k}$ over these matches.

### Why three matrices of order ten suffice

With the convention $U_qU_r=U_{r\circ q}$, work in the complex permutation algebra with this same multiplication and involution $q^*=q^{-1}$. Use three signed permutation matrices on the ten pairs $a<b$. Row $(a,b)$ has a single nonzero entry in the column given by sorting $q(a),q(b)$. The entries in the three matrices are respectively $1$, $\operatorname{sgn}(q)$ and the sign of $q(b)-q(a)$. These are involution-preserving representations with the stated multiplication. For the last matrix the signs multiply because they record the orientation of a pair under composition.

Their direct sum is faithful on the entire algebra. The verifier flattens each triple into 300 entries and checks that the resulting 120 rows have rank 120 modulo the prime 101, which suffices over the complex numbers. Positivity in this faithful image implies positivity in every tensor representation. Indeed a real polynomial interpolating the square root on the finite spectrum of a positive image gives a Hermitian square root inside that image. Faithfulness lifts the identity expressing the element as a Hermitian square to the permutation algebra, and hence to every tensor dimension. This argument uses no decomposition table for the symmetric group.

Run `python3 -B allcuts5.py` alongside *verify5.py*. The same coefficient and elimination tests now use endpoints $0,2/5,1/2,2/3,4/5,\infty$. The two tails use $Q_A=0$, and each of the three interior intervals is checked for each of the five cuts. After clearing $120\cdot64^2$, the three representations and five coefficients give $(2+3\cdot5)\cdot3\cdot5=255$ exact positive-semidefinite checks on real matrices of order 20. This proves (4).

The perturbation bound above also applies to (3), replacing $3t^4|\det D|^2$ by $3t^4|\det D|^2-1200L^4\epsilon$. Indeed the difference of the two slack operators annihilates the symmetric subspace, so its expectation error is at most its norm times $\operatorname{tr}(\rho(I-P_{\rm sym}))$.

### An exact optical check

The polarization vector in [Pioge et al., Eq. (28)](https://arxiv.org/pdf/2612.04308#page=7) has eigenvalue $112t^2$ for $W(G(t))$, verified by direct coefficient multiplication in *allcuts5.py*. At $\eta=2/3$ it therefore gives the enhancement ratio $24/23$. At $\eta=5^{-1/4}$ it gives $7/(3\sqrt5)$.

For context the full Schur power spectrum is already given by [Tran, p. 13](https://files.ele-math.com/articles/mia-25-01.pdf#page=13). With $c=1/t$ and the scaling by $t^4$ of the permutation weights, the nonzero values are $p(t),24,40t,64t,40t^2,112t^2,120t^3$. The regular permutation block bounds all internal dimensions by the distinct-label refinement argument. The largest possible ratio over the five-photon optical family with nonzero baseline and arbitrary internal states is thus exactly $7/(3\sqrt5)$. Indeed $120t^3\le p(t)$ by $5t^3(1-t)\le135/256$, $64t/p(t)$ peaks at $2/15^{1/4}$, and $112t^2/p(t)$ peaks at $7/(3\sqrt5)$. The polarization vector attains the last bound. The additional point of (3) is that even one strict increase over the baseline excludes all PPT mixtures.
