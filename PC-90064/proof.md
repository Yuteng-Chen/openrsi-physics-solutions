# A fixed-window criterion for dissipation and exact reversible reconstruction from word ranks

This is a partial answer to [PC-90064, proposal #1009](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009). Use the problem's time step $\Delta$, deterministic observation map, stationary start, and entropy convention throughout. All arguments apply without bounds on the size or jump rates of the approximating models.

## Results

Pass to the two-sided stationary version of the observed law $P$. Index a real matrix by finite words, including the empty word $\varnothing$. For a word $u=u_1\cdots u_j$, read it into the past starting at time zero. Read $v$ into the future starting at the same point. Define

$$
 H(u,v)=P(Y_{1-i}=u_i\text{ for }1\le i\le |u|,\quad
             Y_{i-1}=v_i\text{ for }1\le i\le |v|).
$$

Let $r=\operatorname{rank}H$. For each active label $a$, let $r_a$ be the rank of the submatrix with both words beginning with $a$. The empty row and column are sums over one-letter rows and columns. Different nonempty first letters give zero entries, so $r=\sum_a r_a$. Conditional independence of past and future given the central microscopic state factors $H$ through the hidden state space. In particular $r$ is finite, and every exact hidden model has at least $r$ states. This reasoning does not assume time symmetry.

**Theorem 1.** For every target in the question, let $d_{\rm act}$ be the number of active labels, $k=r-d_{\rm act}+1$, $m_*=2k$ and let $\delta_*$ be the infimum TV distance of $P_{0:m_*}$ to the same block of a finite detailed-balance model. Then

$$
 E_{\rm fin}(P)>0 \iff \delta_*>0,\qquad
 E_{\rm fin}(P)\ge\frac{8\delta_*^2}{m_*}.
$$

Section 1 gives explicit error bounds for extending an approximate match on this one block to longer words and entire longer blocks. The required window has $2(r-d_{\rm act})+3$ frames, at most $2r-1$ when there are at least two active labels. A one-label law is already equilibrium. Neither the rank nor an appropriate short-word basis needs to be bounded uniformly over the competing models.

**Theorem 2.** Suppose every $r_a\le2$. The number of labels having rank two is unrestricted. The following statements are equivalent.

1. $\delta_*=0$.
2. $E_{\rm fin}(P)=0$.
3. $E_{\rm exact}(P)=0$.
4. $P$ has an exact finite detailed-balance realization with precisely $r$ states at the specified sampling interval.

In particular $E_{\rm exact}>0$ implies $E_{\rm fin}>0$ in this class. A counterexample to the full question needs at least one conditional rank of three or more. Section 4 gives time-symmetric examples beyond first-order Markov observations on both sides of this criterion.

**Theorem 3.** If $\delta_*=0$, construct the canonical symmetric generator $A=\Delta^{-1}\log T$ and label projections $E_a$ from the observed law as in Section 2. Define
$$
 n_a=\operatorname{rank}\big(E_a A(I-E_a)\big).
$$
The exact minimal realization in Theorem 2 still follows provided each label satisfies $r_a\le2$ **or** $n_a\le1$. In particular a counterexample to the unrestricted implication must have a label with both $r_a\ge3$ and $n_a\ge2$. These ranks concern a canonical linear representation determined by $P$. No restrictions on any given hidden model are imposed.

## 1. Extrapolating a short block

Let $d$ denote the size of the common alphabet, including any inactive letters. Write $h_v=H(\cdot,v)$. Prepending a letter gives a well-defined linear map $A_a h_v=h_{av}$. Indeed, a nonempty past word $u$ with first letter different from $a$ gives zero. If it begins with $a$, then $H(u,av)=\sum_b H(bu,v)$ by translating the center one step. For $u=\varnothing$, use the same identity with $u$ replaced by the one-letter word $a$. This proves preservation of every column relation. The same argument for the reversed process proves the corresponding row statement.

Starting with the nonzero empty column, the span of all columns of length at most $j$ grows strictly until it stabilizes, since equality at consecutive steps gives invariance under all $A_a$. Restricted to nonempty rows, the one-letter columns have disjoint supports for distinct active letters. Their one-letter minor is diagonal with strictly positive active-label probabilities. They are therefore independent, and their sum is the empty column, including at the empty row. Thus the span has dimension $d_{\rm act}$ at $j=1$ and reaches $r$ by $j=k=r-d_{\rm act}+1$. The same is true for rows. Choose column words $b_1=\varnothing,b_2,\ldots,b_r$ and row words $a_1,\ldots,a_r$, each of length at most $k$, with $M_{ij}=H(a_i,b_j)$ nonsingular. Write $c(v)$ for the column coordinates in this basis, using $A_a$ also for the matrix in these coordinates. Then

$$
 c(v)=M^{-1}(H(a_i,v))_i,\qquad
 \|c(v)\|_1\le K:=\max\left(1,\sum_{ij}|(M^{-1})_{ij}|\right).
$$

Each column of each $A_a$ has 1-norm at most $K$. No conditioning bound on the competing hidden model is involved.

Take any finite equilibrium law $R$ whose $m_*+1$ frame block is within $\varepsilon$ of the target. Work on the microscopic $L^2$ space of its stationary law. Write $T$ for its one-step transition operator, $E_a$ for the label projections and $v_w$ for the conditional probability of seeing the word $w$ given the central state. In particular $v_\varnothing=1$ and $v_{aw}=E_a T v_w$. The operator $T$ is a self-adjoint contraction and $H_R(u,v)=\langle v_u,v_v\rangle$ by detailed balance. The two central label events may overlap. This causes no double counting since the label is deterministic given the state.

Let $V$ have columns $v_{b_j}$. Define $\rho_a=E_a T V-VA_a$. Each column of $\rho_a$ is a linear combination of words of length at most $k+1$ with absolute coefficients summing to at most $1+K$. The corresponding column combination for $H$ vanishes. All relevant pairs of these short words fit in $2k+1$ frames, so their entries for $H_R$ differ from those of $H$ by at most $\varepsilon$. Expanding inner products gives

$$
 \|\rho_a e_j\|\le (1+K)\sqrt{\varepsilon},\qquad
 |\langle v_{b_i},\rho_a e_j\rangle|\le(1+K)\varepsilon.
$$

**Linear error control for entire blocks.** Set $D_w=v_w-Vc(w)$. The recurrence is
$$
 D_\varnothing=0,\qquad D_{aw}=E_a T D_w+\rho_a c(w).
$$
All norms below are in the stationary microscopic $L^2$ space unless marked otherwise. For each $j$, the coordinate formula gives $\sum_{|s|=j}\|c(s)\|_1\le K$, since the entries $H(a_i,s)$ are nonnegative and sum over these words to at most one for each $i$. Define nonnegative functions using pointwise absolute values,
$$
 F_j=\sum_{|w|=j}|D_w|,\qquad
 G_j=\sum_{a,\ |s|=j}|\rho_a c(s)|,\qquad
 B=dK(1+K).
$$
Then $\|G_j\|\le B\sqrt{\varepsilon}$. Positivity of the Markov operator on functions and the partition into labels give $F_{j+1}\le T F_j+G_j$ pointwise. As $F_0=0$, contraction gives
$$
 \|F_j\|\le jB\sqrt{\varepsilon}.
$$
Summing $|\langle 1,Vc(w)\rangle-P(w)|$ over words of length $L$ costs at most $K\varepsilon$ by the basis word marginals and the coordinate bound. Thus
$$
 2d_{\rm TV}(P_{0:L-1},R_{0:L-1})
 \le K\varepsilon+ LB\sqrt{\varepsilon}. \tag{1}
$$

A stronger bound for small errors follows by expanding $\langle1,D_w\rangle$ one letter at a time. For each prefix length $i=0,\ldots,L-1$, write $w$ as the reversal of $u$ followed by a letter $a$ and a suffix $s$ of length $j=L-i-1$. The adjoint of the prefix product applied to $1$ equals $T v_u=\sum_b v_{bu}$, including $i=0$. Thus the contribution at this position is
$\sum_b\langle v_{bu},\rho_a c(s)\rangle$.
Use $v_{bu}=Vc(bu)+D_{bu}$. The total of the absolute values of the first parts, summed over all words and $b$, is at most
$$
 (1+K)\varepsilon
 \sum_{|u|=i,b}\|c(bu)\|_1
 \sum_{a,|s|=j}\|c(s)\|_1
 \le dK^2(1+K)\varepsilon.
$$
For the second parts, sum pointwise absolute values before applying Cauchy-Schwarz. This gives
$$
 \sum_{|u|=i,b,a,|s|=j}|\langle D_{bu},\rho_a c(s)\rangle|
 \le \langle F_{i+1},G_j\rangle\le(i+1) B^2\varepsilon.
$$
Together with the same basis marginal error this yields
$$
 2d_{\rm TV}(P_{0:L-1},R_{0:L-1})
 \le \left[K+LdK^2(1+K)+\tfrac12 L(L+1)B^2\right]\varepsilon. \tag{2}
$$

Thus $\delta_*=0$ gives finite equilibrium approximations on every fixed window. This proves $E_{\rm fin}=0$ in this direction.

For the converse use the arithmetic reversible companion of any admissible model, as in [Aznagulov, Lemma D.0](https://arxiv.org/abs/2609.14623v2). Replace the two stationary fluxes $a,b$ on each undirected edge by their average and retain the stationary law. This gives an irreducible equilibrium model on the same support. The path relative entropy to the companion over a time interval of length $s$ is the sum over edges of

$$
 s\left(a\log\frac{2a}{a+b}+b\log\frac{2b}{a+b}\right)
 \le \frac{s}{4}(a-b)\log(a/b).
$$

The path formula follows by taking expected jump counts and integrating holding-rate differences, which cancel in the stationary sum. For the inequality set $x=|a-b|/(a+b)$, divide by $a+b$ and differentiate the difference of the two sides without $s$. Its derivative is $\tfrac12(x/(1-x^2)-\operatorname{arctanh}x)\ge0$ and the difference vanishes at zero. Data processing and Pinsker's inequality bound the block TV change by $\sqrt{m_*\Delta\sigma/8}$. If the original block was within $\varepsilon$ of $P$, then
$\delta_*\le\varepsilon+\sqrt{m_*\Delta\sigma/8}$.
Taking the infimum and the limit proves Theorem 1.

## 2. A symmetric representation with positive fractional-time words

Suppose $\delta_*=0$. Choose equilibrium models $R_j$ converging on that window, hence on all finite windows by (1). Write $T_j,E_{a,j},v_{w,j}$ for the preceding objects. Their reflected Gram matrices converge entrywise to $H$, so $H$ is symmetric positive semidefinite. Realize it as the Gram matrix of spanning vectors $v_w$ in an $r$-dimensional real Hilbert space $\mathcal H$. Write $v=v_\varnothing$, which has norm one.

There are orthogonal projections $E_a$ and a self-adjoint positive contraction $T$ on this space, obtained from the rules

$$
 E_a v_w=\mathbf1_{\{w_1=a\}}v_w\quad(w\ne\varnothing),\quad
 E_a v=v_a,\qquad T v_w=\sum_b v_{bw}.
$$

These are exactly the rules in every approximant. For any finite linear combination, convergence of Gram matrices passes the contraction inequalities and inner products to the limit. In particular a null relation maps to a null relation. Orthogonality, $\sum E_a=I$, $Tv=v$, $E_aT v_w=v_{aw}$ and $\dim E_a\mathcal H=r_a$ follow. Here and below positivity of $T$ as a quadratic form follows from the positive spectrum of each sampled reversible CTMC.

**Invertibility matters at a fixed sampling interval.** Let $S=e^{\Delta Q_0}$ come from any one exact finite model in the question. No detailed balance of that model is assumed. For $k\ge0$, $\langle v_u,T^k v_w\rangle$ is the probability of the past word $u$ and the future word $w$ starting at time $k$. This follows by the approximants' finite-window laws. Conditioning on the central hidden state in the exact model gives a representation $\ell_u^{\mathsf T}S^k f_w$, also for $k=0$. Hence the characteristic polynomial of $S$ annihilates $T$ by Cayley-Hamilton and spanning. It has nonzero constant term since $S$ is invertible. Thus $0<T\le I$. Moreover $S^k$ tends to the stationary projection by finite irreducibility in continuous time. The same matrix elements then give $T^k\to vv^{\mathsf T}$, so the fixed space of $T$ is one-dimensional.

For every real $t\ge0$ take $T^t$ by spectral calculus, with $T^0=I$. Every scalar expression

$$
 \langle v,E_{a_0}T^{t_1}E_{a_1}\cdots T^{t_s}E_{a_s} v\rangle \tag{3}
$$

is nonnegative. Indeed the corresponding expression for $R_j$ is an ordinary probability at elapsed times $t_i\Delta$. For each positive $t_i$, uniformly approximate $x^{t_i}$ on $[0,1]$ by a polynomial. Operator norm errors are bounded by the same uniform errors for every approximant and for $T$. Telescoping a fixed finite product makes the total error uniformly small. Polynomial expressions converge since they reduce to finite linear combinations of integer-time observations, including zero gaps. This proves (3), without controlling the fastest hidden rates.

For each active label, form $C_a$ as the closed conic hull of all vectors $E_a T^{t_1}E_{a_1}\cdots T^{t_s}E_{a_s}v$, allowing $s=0$. Each spans its label space since the integer-time words suffice. Any two generators have nonnegative inner product by reversing one product and using (3). The cone is therefore acute in the sense of pairwise nonnegative inner products. Both the map $E_aT^tE_b$ and its transpose preserve the respective cones, in opposite directions, by concatenation.

## 3. Simultaneous orthogonal coordinates in every label of dimension at most two

A spanning closed acute cone in a two-dimensional Euclidean space is a sector of angle in $(0,\pi/2]$. In orthonormal bisector coordinates write its two generating rays as $(1,\pm p)$ with $0<p\le1$. Fix the orthonormal basis $(1,\pm1)/\sqrt2$ once per label.

Consider any block $B=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ from a sector of slope $q$ to one of slope $p$ in these bisector coordinates. Suppose it preserves the sectors and its transpose does so in reverse. For arbitrary signs $\sigma,\tau\in\{-1,1\}$ the two inclusions give

$$
 pa+\sigma pq b+\tau c+\sigma\tau qd\ge0,\qquad
 qa+\sigma b+\tau pq c+\sigma\tau pd\ge0 .
$$

Adding these and using the same statement with both signs reversed yields

$$
 (p+q)(a+\sigma\tau d)\ \ge\ (1+pq)|\sigma b+\tau c|.
$$

Since $1+pq-(p+q)=(1-p)(1-q)\ge0$, every matrix entry
$(a+\sigma b+\tau c+\sigma\tau d)/2$ in the fixed bases is nonnegative. This single choice works for every block and every time, including a label's diagonal block. A one-dimensional cone is a ray. Take its positive unit vector. A ray-to-sector block has nonnegative entries since its image lies in the sector, and the transpose handles the reverse case.

Apply the argument to $E_a T^t E_b$ for all $t\ge0$. In the combined orthonormal basis every $T^t$ is entrywise nonnegative. The vector $v$ also has nonnegative entries since $E_a v\in C_a$. They are all strictly positive. Indeed a zero coordinate of $v=T v$ forces every entry of that row of $T$ leading to the support of $v$ to vanish. The coordinate space supported there is then invariant under $T$ and all $E_a$, contradicting spanning by the words unless it is the whole space.

Set $A=\Delta^{-1}\log T$. This real symmetric matrix has nonnegative off-diagonal entries by the right derivative at zero of $e^{sA}=T^{s/\Delta}$. As $Av=0$, the matrix
$$
 Q=\operatorname{diag}(v)^{-1}A\operatorname{diag}(v)
$$
is a row generator, with detailed balance for the probability masses $v_i^2$. Its support is reciprocal, and it is irreducible since a disconnected support would give more than one fixed direction of $T$. The diagonal masks $E_a$ now label the coordinates deterministically. Telescoping the diagonal similarities in every sampled word probability recovers $\langle v,v_w\rangle=P(w)$. The result uses exactly $r$ hidden states, minimal even among irreversible models by the initial rank bound. Together with $0\le E_{\rm fin}\le E_{\rm exact}$ this proves Theorem 2.

### Labels with a single direction of incoming transitions

To prove Theorem 3 combine the preceding sector bases for labels of rank at most two with a different construction at each higher-rank label. Write $v_a=E_a v$, $A_{ab}=E_a A E_b$, using just the indicated domain and range. The one-label case is trivial. For any proper active label $a$, the block $A_{aa}$ is negative definite. Indeed $A\le0$, its kernel is spanned by $v$, and $v$ has positive norm outside the label. Define
$$
 z_a=-A_{aa}v_a=\sum_{b\ne a}A_{ab}v_b,\qquad
 \langle z_a,v_a\rangle>0.
$$
For $a\ne b$ the maps $A_{ab}$ preserve the cones in Section 2, because they are limits of $E_a T^{s/\Delta}E_b/s$ as $s\downarrow0$. In particular $A_{ab}v_b\in C_a$ and $\langle v_a,A_{ab}v_b\rangle\ge0$.

When $r_a>2$ and $n_a\le1$, all incoming ranges lie on the line spanned by $z_a$. Take an orthonormal eigenbasis of $A_{aa}$ with the signs chosen to make the coordinates of $v_a$ nonnegative. The coordinates of $z_a$ are then nonnegative as well. In this basis the within-label generator is diagonal. For every $b\ne a$, symmetry gives
$$
 A_{ba}=(A_{ba}v_a)\frac{z_a^{\mathsf T}}{\langle z_a,v_a\rangle}.
$$
If $b$ has rank at most two, $A_{ba}v_a$ has nonnegative coordinates in its sector or ray basis. If $b$ is another higher-rank label, this vector is a multiple of $z_b$. The multiple is nonnegative by testing against $v_b$. All off-diagonal entries of the resulting $A$ are thus nonnegative. For blocks between two small labels, including a diagonal block, use the sector argument for $T^t$ followed by the right derivative as before.

Now $T=e^{\Delta A}$ is entrywise nonnegative, since one may add a scalar multiple of the identity to $A$ to make every entry nonnegative and use the exponential series. The preceding support argument gives strict positivity of $v$, and the same diagonal similarity yields the required minimal equilibrium generator. This proves Theorem 3.

### A finite matrix formulation

If the observable rank is given or obtained from an exact finite model, the representability test in Theorem 2 can be expressed in finitely many real matrix conditions. Use the basis words of Section 1 to determine the matrices $A_a$ and their sum $T$ from the $2k+1$ frame window. The putative Gram matrix in that basis is $G_{ij}=H(b_i,b_j)$. Test that it is symmetric positive definite, that $T$ is a self-adjoint positive definite contraction for this metric with simple fixed vector $v=c(\varnothing)$, and that $E_a=A_aT^{-1}$ are mutually orthogonal projections summing to $I$. Check $\|v\|=1$ and $\langle v,e_i\rangle=P(b_i)$. Failure precludes $\delta_*=0$ by Section 2.

Otherwise take orthonormal coordinates respecting the projections and ask whether an orthogonal transformation within each label space makes $v$ strictly positive and every off-diagonal entry of $\log T$ nonnegative simultaneously. Necessity follows from Section 3 for the profiles in Theorem 2 or Theorem 3. The ranks $n_a$ in the latter are determined from the same matrices when the preliminary tests pass. Sufficiency follows from the displayed generator construction and the exact recurrences $c(aw)=A_ac(w)$. With matrix-logarithm entries treated as given real coefficients, this is a finite system of polynomial equalities and inequalities in the basis changes. This statement does not promise a decision procedure for equality tests on unrestricted descriptions of real numbers.

## 4. Examples beyond Markov observations

### Arbitrarily many rank-two labels with zero cost

Use $2d$ states $(a,i)$ for $d\ge2$ labels $a$ and two copies $i=0,1$. The label forgets $i$. Let $J$ average over the entire state space and $B$ average over copy zero while fixing copy one pointwise. For $b,c>0$ take
$$
 Q=b(J-I)+c(B-I).
$$
This is symmetric and irreducible. Its two averaging projections commute. The conditional probabilities of seeing the same label after one step, starting at $(a,0)$ and $(a,1)$, differ in magnitude by
$$
 e^{-b\Delta}(1-e^{-c\Delta})(1-1/d)>0.
$$
Therefore the vectors for words $a$ and $aa$ are linearly independent within label $a$. At equilibrium their Gram matrix is positive definite. Each label has rank two and the total rank is $2d$. Moreover, conditioned only on the central label $a$, the past and future indicators of that same label have covariance equal to the positive variance of the two conditional probabilities. This rules out a first-order Markov observation law.

### Arbitrarily large conditional ranks with one incoming direction

Fix $d\ge2$ labels and arbitrary positive integers $m_a$ for their state counts. Choose positive numbers $w_{ai}$, distinct within each label, and take the symmetric generator with off-diagonal rates $Q_{ai,bj}=w_{ai} w_{bj}$ for $a\ne b$ and zero within-label jump rates. It is irreducible and has uniform equilibrium. The block $Q_{aa}$ is diagonal with distinct entries $-w_{ai}\sum_{b\ne a,j} w_{bj}$. In the microscopic representation the span of sampled word vectors contains the constant and is invariant under the label masks and $T=e^{\Delta Q}$. It is therefore invariant under $Q=\Delta^{-1}\log T$, which is a polynomial in $T$ by interpolation on its finite positive spectrum. Within label $a$, repeatedly applying $Q_{aa}$ to the label indicator spans all $m_a$ coordinates by the Vandermonde determinant. Hence the word space is the whole space, $r_a=m_a$ and $n_a=1$ for every label. This illustrates the unbounded ranks allowed in Theorem 3.

### A time-symmetric observed process with a strictly positive floor

Use the four-cycle $\mathbb Z/4$ with clockwise rate $5\pi/(6\Delta)$ and counterclockwise rate $\pi/(6\Delta)$. Observe the signs $f=(1,1,-1,-1)$ in cyclic order. The stationary law is uniform. The reflection $j\mapsto1-j$ preserves the label and exchanges the two rates, so the observed law is time symmetric.

On the two Fourier modes supporting $f$, the generator eigenvalues are $(-\pi\pm 2\pi i/3)/\Delta$. Thus the sign correlation at lag $j$ is
$$
 C_j=e^{-\pi j}\cos(2\pi j/3).
$$
In particular $C_1=-e^{-\pi}/2$ and $C_2=-e^{-2\pi}/2\ne C_1^2$. By the half-turn sign symmetry, conditioning on either central sign gives conditional product moment $C_2$ for the neighboring signs and conditional means equal to the central sign times $C_1$. Their nonzero conditional covariance proves failure of the first-order Markov property. The two-by-two conditional moment matrix using the constant and the neighboring sign consequently has nonzero determinant. These are linear combinations of words starting at the central sign, so each label has rank at least two and hence exactly two by the two microscopic states of that label.

For every sampled equilibrium model the one-step sign correlation is nonnegative by positivity of its transition operator. Since the product of the observed signs lies in $[-1,1]$, the two-frame TV separation is at least $e^{-\pi}/4$. The companion estimate with one gap therefore gives
$$
 E_{\rm exact}\ge E_{\rm fin}\ge e^{-2\pi}/2>0.
$$

## 5. Relation to earlier results and remaining scope

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009) gives bounded-architecture and first-order Markov baselines. The finite-window reduction above allows arbitrarily many hidden states and applies to every finite-rank target of the specified kind. It identifies one sufficient window for positivity. Determining the distance to the unrestricted equilibrium class can itself be difficult.

[Asagiri, submission #1077](https://github.com/OpenRSI-Foundation/physics-commons/issues/1077), [pinned proof, Sections 1–3](https://github.com/renasagiri/pc90064-snapshot-hankel-dissipation-floor/blob/d34406a9b4bb9acfc75a578a2b0a2b9d5043b77d/submission/proof.md), establishes closure for symmetric one-step pairs with $\operatorname{tr}(K_2-K_1^2)=0$, where $K_j$ is the lag-$j$ label kernel. It also constructs arbitrarily late witnesses and obtains direct residual bounds. Its proof uses polynomial approximation of fractional powers for the resulting label chain. Here we propagate a short-block error for arbitrary observable rank, reconstruct fractional-time products on the entire prediction space, and allow the zero-cost law itself to retain memory. For example, in the first family of Section 4, on mean-zero label functions $K_j$ acts by $e^{-bj\Delta}(1+e^{-cj\Delta})/2$, so the trace defect equals $(d-1)e^{-2b\Delta}(1-e^{-c\Delta})^2/4>0$. The four-cycle has defect $C_2-C_1^2<0$. The new rank conditions and the trace equality are different hypotheses.

[Petkov, Theorems 3.1 and 3.2 and Appendices A–B](https://hexagonmath.org/pdf/2611.00658v1) treats low reflected rank up to the number of active labels plus one, and binary rank $(2,2)$ compression from an existing equilibrium realization. His Appendix A also describes Dharmadhikari's earlier discrete-time conditional-rank theorem. The present argument starts with fixed-grid equilibrium approximability, reconstructs fractional-time positivity despite potentially unbounded hidden rates, and gives one simultaneous orthogonal basis for any number of two-dimensional label spaces. The result retains continuous-time detailed balance at the sampling interval specified in the question.

The equilibrium companion estimate is included with its proof and credited to [Aznagulov, Lemma D.0](https://arxiv.org/abs/2609.14623v2). The general implication remains open when a label has both $r_a\ge3$ and $n_a\ge2$ in the representation of a zero-floor law.
