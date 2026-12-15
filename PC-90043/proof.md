# A quantitative eleven-setting enclosure

Use the problem statement and normalization in [#729](https://github.com/OpenRSI-Foundation/physics-commons/issues/729). The comparison is for exactly eleven rates in the specified units. The result is partial.

## 1. The explicit panel

Number legs from 1 to 8, and identify a subset $S$ with the sum of $2^{j-1}$ over its elements. Bit 1 denotes an inserted minus screen. Write $\Omega=255$ and $\bar S=\Omega\setminus S$. For each fixture write $a_S$ for its pure Einstein coefficient and $b_{Sj}$ for its contact coefficients.

For each setting in [design.json](design.json), a quadruple $[a,b,c,d]$ denotes a ket $(a+ib,c+id)/\sqrt{a^2+b^2+c^2+d^2}$. On outgoing legs 1, 2, 3 and 7 replace the pair by its swapped conjugate before inserting. Write $x_S$ for the product of the eight selected components. Then

$$
\sum_S |x_S|^2=1,\qquad
A=\sum_S a_Sx_S,\qquad B_j=\sum_S b_{Sj}x_S,\qquad
G_j=2\operatorname{Re}(\bar A B_j).
$$

The eight normalization roots cancel in the rate derivative, leaving a product of eight positive integers in the denominator. The verifier uses exact Gaussian rationals to build all eleven rows.

Let $R$ be the integer matrix in [jacobian_scaled.csv](jacobian_scaled.csv) and $k=10^{15}$. The verifier checks $R_{ij}=\lfloor kG_{ij}\rfloor$ componentwise. Hence $\|G-R/k\|_2\leq\|G-R/k\|_F<11/k$. For $L=0.00661222$, every leading principal minor of

$$
R^{\mathsf T}R-(kL+11)^2I
$$

is a positive integer, as checked by fraction-free elimination. The smallest singular value of the proposed panel therefore exceeds $L$. For later comparison, the integer vector $u$ listed in the verifier also satisfies

$$
\|Ru\|_2^2<(k\cdot0.0066123-11)^2\|u\|_2^2.
$$

Thus the smallest singular value of this specific panel is below $0.0066123$.

## 2. A two-dimensional upper comparison

Let $c_f=(b_{0,1},b_{0,3})$ on fixture $f$. The all-plus word has first four entries $(c_{f1},ic_{f1},c_{f2},ic_{f2})$ and the all-minus entries are their conjugates. Every other word vanishes in these columns. Along a complex displacement $z=(\delta A_0,\delta B_0)^{\mathsf T}$ with the other seven real coordinates fixed, the derivative of one rate is

$$
2\operatorname{Re}\left[h(c_fz)\right],
\qquad h=\bar A x_0+A\bar x_\Omega.
$$

For $\|z\|_2=1$, the corresponding real directions $z,iz$ are orthonormal. The mean of their squared responses to this rate is $2|h|^2|c_fz|^2$. A minimum over all unit real directions cannot exceed the average on this pair.

Sections 3 and 4 certify uniform constants $W_1=429.62$ and $W_2=947.3$ for $|h|$. For any $n$ uses of fixture 1, form the Hermitian matrix

$$
M_n=2 n W_1^2 c_1^\dagger c_1+2(11-n) W_2^2 c_2^\dagger c_2 .
$$

Taking the best unit $z$ in the preceding comparison gives $\sigma_{\min}^2\leq\lambda_{\min}(M_n)$. If a fixture is used at most once the first four columns have real rank at most three, hence the full Jacobian is singular. For $n=2,\ldots,6$, the verifier checks $\det(M_n-L^2 I)<0$ by rational arithmetic, which gives a strict upper bound below $L$. For $n=7,8,9$ we will keep track of each row's shortfall from $W_f$ and use a second test direction. The resulting upper bounds are given in Section 5.

## 3. Quadratic decomposition and partial transposes

The product constraint gives $x_U x_V=x_0 x_{U\cup V}$ for disjoint masks. This lets us distribute each coefficient of $A x_0$ among many quadratic terms. For each fixture, the certificate specifies a symmetric complex matrix $P$ on distinct, disjoint mask pairs, a Hermitian matrix $D$ and three positive semidefinite Hermitian matrices $M_T$ for $T\in\{3,5,65\}$. Put

$$
 e_S=a_S-\sum_{U\sqcup V=S}P_{UV},\qquad
 \epsilon=\sum_S(|\operatorname{Re}e_S|+|\operatorname{Im}e_S|),
$$

where the sum uses ordered disjoint pairs. The verifier checks $\epsilon<10^{-5}$ in each file and verifies

$$
 \begin{pmatrix}
  \operatorname{Re}D+\operatorname{Re}P & -\operatorname{Im}D+\operatorname{Im}P\\
  \operatorname{Im}D+\operatorname{Im}P & \operatorname{Re}D-\operatorname{Re}P
 \end{pmatrix}\succeq0.
$$

On the real and imaginary parts of any vector $y$ this states that $y^\dagger D y+\operatorname{Re}(y^{\mathsf T}\bar P y)\ge0$. Rotating $y$ by a common complex phase, then taking $y=\bar x$, gives $|x^{\mathsf T}P x|\le y^\dagger D y$. Since $|x_0 x_S|\le1$, the error in replacing $A x_0$ by $x^{\mathsf T}P x$ is at most $\epsilon$.

Denote by $\Gamma_T$ the partial transpose swapping the row and column bits on $T$. On a product vector $y$ its quadratic form has the identity

$$
 y^\dagger\Gamma_T(M_T)y=(y^{(T)})^\dagger M_T y^{(T)}\ge0,
$$

where $y^{(T)}$ conjugates just the local factors on $T$. This follows by interchanging the two indices for each of these factors in the sum. Consequently, with $R=D+\sum_T\Gamma_T(M_T)$,

$$
 |A x_0|\le y^\dagger R y + \epsilon.
$$

Write $J$ for bitwise complement on the mask basis. The tree has $a_{\bar S}=\bar a_S$, checked exactly. Applying the same estimate to $J\bar x$, which is a product vector with Einstein amplitude $\bar A$, gives $|A x_\Omega|\le y^\dagger J\bar R J y+\epsilon$.

### Two different comparisons

For fixture 1 the verifier checks
$$
 R+J\bar R J+2\epsilon I\preceq W_1 I.
$$
Hence $|h|\le |A|(|x_0|+|x_\Omega|)\le W_1$.

For fixture 2, let $E$ be the diagonal projection onto masks containing exactly two legs of $\{4,5,6,8\}$ and between one and three of $\{1,2,3,7\}$. The verified inequality is
$$
 R+\epsilon I\preceq W_2(I-\tfrac{50}{147}E).
$$

The $\binom42(2^4-2)=84$ masks of $E$ occur in 42 complementary pairs. For each pair $|x_S|^2+|x_{\bar S}|^2\ge2|x_0 x_\Omega|$ by the product constraint. Therefore $y^\dagger E y\ge84|x_0 x_\Omega|$.

If $|x_0|^2\ge7/200$, set $r=|x_\Omega|/|x_0|$. Since $(50/147)84(7/200)=1$, this gives
$$
 |h|\le (1+r)|A x_0|\le W_2(1+r)(1-r)\le W_2.
$$
By complement symmetry the same holds when $|x_\Omega|^2\ge7/200$. Section 4 treats the remaining region.

### Matrix format and exact checks

[ppt1.bin.gz](ppt1.bin.gz) and [ppt2.bin.gz](ppt2.bin.gz) contain signed little-endian 64-bit integers after gzip decompression. The header has the unit followed by the three partial-transpose masks. All subsequent entries have multiplier $\mathrm{unit}\cdot2^{-40}$. Each of $D,M_3,M_5,M_{65}$ is stored as its real diagonal, real strict upper triangle, and imaginary strict upper triangle, with pairs in lexicographic order. Last come the real, then imaginary, parts of $P_{UV}$ for $U<V$ and $U\cap V=\varnothing$ in the same order. All other entries of $P$ follow by symmetry or vanish.

The two upper comparisons follow by diagonal dominance of the remainders, bounding each complex off-diagonal magnitude by the sum of absolute real and imaginary parts. The program checks every real block for $D,P$ and the real representations of $M_T$ separately. It removes the common unit and scales each block by $2^{56}$. A floating-point Cholesky factor of a slightly smaller matrix, rounded to an integer matrix $V$, only proposes a factor. Every squared row norm of $V$ is checked with Python integers to be below $2^{59}$. Cauchy-Schwarz bounds every absolute sum in a dot product by $2^{59}$. Each original scaled matrix entry has magnitude below $2^{57}$. Signed 64-bit matrix multiplication and subtraction are therefore safe. The exact symmetric residual after subtracting $VV^{\mathsf T}$ is strictly diagonally dominant with positive diagonal. Gershgorin's theorem proves positivity.

## 4. Bernstein bound for fixture 2

Let the two component magnitudes on leg $i$ be proportional to $1-y_i,y_i$ with $0\le y_i\le1$. Here $y_i$ is a real magnitude parameter, independent of the vector used in Section 3. Put

$$
 p_S=\prod_{i\in S}y_i\prod_{i\notin S}(1-y_i),\qquad
 N=\prod_i((1-y_i)^2+y_i^2).
$$

By the triangle inequality $|h|\le(p_0+p_\Omega)\sum_S |a_S|p_S/N$. We certify the following polynomial inequality on the entire unit cube.

$$
 713N+6500(p_0^2+p_\Omega^2)-(p_0+p_\Omega)\sum_S |a_S|p_S\ge0.
$$

In the degree-two Bernstein basis $((1-y)^2,2y(1-y),y^2)$ the tensor net of $N$ has coefficient 1 on binary corners (digits 0 or 2) and zero elsewhere. The terms $p_0^2,p_\Omega^2$ add weight at the two extreme corners. Write $j(S)=\sum_{i\in S}3^{i-1}$. The product $p_0p_S$ contributes $2^{-|S|}$ to entry $j(S)$. Reindexing the other product by $\bar S$ uses $|a_S|=|a_{\bar S}|$ and places the same weight at $3^8-1-j(S)$.

Scale the net by $2^{40}$ and round each subtracted quantity upward with integer square roots. Bisect one variable at a time in cyclic order. For a coefficient triple $(a,b,c)$ the two child triples are

$$
 (a,(a+b)/2,(a+2b+c)/4),\qquad
 ((a+2b+c)/4,(b+c)/2,c).
$$

Rounding each new entry toward negative infinity preserves a lower enclosure because subdivision uses nonnegative weights. The net remains within the initial absolute bound plus one integer per level, well within signed 64-bit range, including the intermediate sums. The checker terminates with 35,376 leaves whose coefficients are all nonnegative.

To conclude, let $u=|x_0|^2$ and $v=|x_\Omega|^2$. Each leg contributes at most $1/2$ to $|x_0x_\Omega|$, so $uv\le 1/256^2$. If $u,v\le q=7/200$, then $(q-u)(q-v)\ge0$ implies
$$
 u+v\le q+uv/q\le q+1/(256^2q)<9/250.
$$
The polynomial bound gives $|h|\le713+6500(u+v)<W_2$. Together with Section 3 this includes all product settings and complex phases.

## 5. A joint bound for the extreme sector and the real $A_2$ response

The key fact about exactly eleven rates is that each row enters with unit weight. We derive a necessary condition by assigning each row a nonnegative loss and bounding a convex function over a simplex.

### Joint estimates for one setting

For a rate on fixture $f$ write $B=B_{11}$, $k=1000|G_{11}|$ and $H=|h|/W_f$. The subscript 11 denotes the real $A_2$ column. We have $0\le H\le1$ and $k\le2000|AB|$. The second set of certificates proves
$$
 H+\lambda_f k\le C_f
$$
under the following conditions.

| Fixture $f$ | $\lambda_f$ | $C_f$ | Condition |
|---|---|---|---|
| 1 | 0.03 | 1.0114 | Every setting |
| 2 | 0.0135 | 1.0296 | $\max(|x_0|^2,|x_\Omega|^2)\ge0.026$ |

To verify these inequalities use the quadratic decomposition from Section 3 twice, with the polynomials
$$
 F=A x_0/W_f,\qquad K=2000\lambda_f AB.
$$
The two pairs $(D_F,P_F)$ and $(D_K,P_K)$ satisfy the same real block positivity condition as in Section 3, and give upper estimates for $|F|$ and $|K|$. This time the symmetric matrices can have entries on overlapping pairs. In a product $x_Ux_V$ every leg selects its minus component zero, one or two times and its plus component the remaining times. Thus the monomial label is the ternary index $j(U)+j(V)$ from Section 4. Sum matrix coefficients over all ordered pairs with the same label. For $F$ the target is $a_S/W_f$ at label $j(S)$, zero elsewhere. For $K$ sum $2000\lambda_f a_U b_{V,11}$ by label. The sums of absolute real and imaginary coefficient errors $\epsilon_F,\epsilon_K$ again bound the errors on all normalized settings.

Let $S=\sum_T\Gamma_T(M_T)$ for three more positive semidefinite matrices with the same masks as in Section 3. For fixture 1 the verifier checks
$$
 D_F+J\bar D_F J+D_K+S+(2\epsilon_F+\epsilon_K)I\preceq C_1 I.
$$
The left side controls $|A|(|x_0|+|x_\Omega|)/W_1+|K|$ on $y=\bar x$, so the first estimate follows.

For fixture 2 let $q=0.026$. The verifier checks
$$
 D_F+D_K+S+(\epsilon_F+\epsilon_K)I\preceq C_2\left(I-\frac{E}{84q}\right).
$$
If $|x_0|^2\ge q$, the complementary-pair argument with $r=|x_\Omega|/|x_0|$ gives $|F|+|K|\le C_2(1-r)$. Hence
$$
 H+\lambda_2 k\le (1+r)|F|+|K|\le (1+r)(|F|+|K|)\le C_2.
$$
The other orientation follows from complement symmetry of both $A$ and $B$, checked in the program.

The files [trade1.bin.gz](trade1.bin.gz) and [trade2.bin.gz](trade2.bin.gz) use the same compressed integer type as in Section 3. They have no header and a common multiplier $2^{-40}$. They store $D_F,D_K,M_3,M_5,M_{65}$ in the Hermitian format, then $P_F,P_K$. For each symmetric matrix the entire upper triangle including the diagonal appears first for the real part and then for the imaginary part. Matrix checks use the same integer positivity and diagonal-dominance tests.

### Passing from one setting to eleven

Assume a panel with $n$ rates on fixture 1 has $\sigma_{\min}\ge t$. In the two-direction test of Section 2 take $z=(10^7,z_2)^{\mathsf T}$ with the following choices.

| $n$ | $t$ | $z_2$ |
|---|---|---|
| 7 | 0.006847 | $766340+2123400i$ |
| 8 | 0.006895 | $684481+2074352i$ |
| 9 | 0.00661222 | $576342+2009114i$ |

Put
$$
 \beta_f=2W_f^2|c_fz|^2,\quad
 D=n\beta_1+(11-n)\beta_2-t^2\|z\|^2,\quad
 \delta_f=D/\beta_f.
$$
In all three cases the checker verifies $0<D<\min_f\beta_f$. The assumed singular-value bound implies $\sum_i\beta_{f_i} H_i^2\ge t^2\|z\|^2$. Thus
$$
 u_i=(1-H_i^2)/\delta_{f_i}\ge0,\qquad \sum_i u_i\le1.
$$
In particular each $u_i\le1$, so $H_i\ge\sqrt{1-\delta_{f_i}}$. This is where having unit weights matters.

Take $r_f$ to be $\sqrt{1-\delta_f}$ rounded down on a grid of spacing $10^{-10}$. For all three tests,
$$
 W_2 r_2>713+6500\left(q+\frac{1}{256^2 q}\right).
$$
By Section 4, both extreme probabilities cannot be below $q$ on a fixture-2 row. The joint estimates therefore apply to every row of the hypothetical panel.

Since $\sqrt{1-\delta_f u}$ is concave on $[0,1]$, it is bounded below by $(1-u)+r_fu$. Consequently
$$
 k_i\le\frac{C_{f_i}-1+(1-r_{f_i})u_i}{\lambda_{f_i}}.
$$
The square of this nonnegative affine upper bound is convex in $u_i$ and lies below its chord. Define
$$
 b_f=\left(\frac{C_f-1}{\lambda_f}\right)^2,\qquad
 d_f=\left(\frac{C_f-r_f}{\lambda_f}\right)^2-b_f.
$$
It follows that
$$
 \sum_i k_i^2\le n b_1+(11-n)b_2+\max(d_1,d_2)<(1000t)^2.
$$
The three left bounds are below $46.305,46.363,36.939$, respectively. All comparisons are made exactly in [tradecheck.py](tradecheck.py). This contradicts the singular-value requirement on the eleventh coordinate direction. Every threshold $t$ in the table is therefore a strict upper bound for its split.

Combining Sections 1, 2 and 5, every maximizer allocates either seven or eight rates to fixture 1, and $\Lambda<0.006895$.

## 6. Constructing the amplitudes

### Contacts

The screen identity $v(t_i)^{\mathsf T}v(t_j)=-2(t_i-t_j)^2$ implies that the square-free coefficient for a two-leg $p_+$ block, with its energy factors removed, is $(t_i-t_j)^4/3$. A three-leg $q_+$ block contributes $[(t_i-t_j)(t_j-t_k)(t_k-t_i)]^2$. A minus block conjugates these expressions. For each monomial, sum over ordered disjoint blocks covering the required legs, with repeated blocks treated as separate factors. Form the eleven real-coordinate derivatives in the posted order and multiply by $2\prod e_i^2$. This uses injection one. Only the optional archive comparison uses the archive's synthetic scale.

### Einstein coefficient

The integer algorithm batches real and imaginary screen insertions across the subsets of the seven legs other than the amputation leg. It implements the reduced Ricci equations and amputation of the [pinned convention](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/eight-graviton-rate-design/checks/g17_eight_graviton_matching.py#L240-L293) in a square-free Fourier series. Products are ordered disjoint-subset convolutions. A derivative acts on a mode with total covariant momentum $p$ by $ip$. With $g_\varnothing=\eta$ write

$$
 L_{aij}=p_i g_{ja}+p_j g_{ia}-p_a g_{ij},\quad
 C^a{}_{ij}=g^{ab}L_{bij},\quad H_i=g^{ab}L_{iab}.
$$

Thus $\Gamma^a{}_{ij}=i C^a{}_{ij}/2$. Inverse metric terms follow from $g g^{-1}=I$. The mode's fourfold Ricci coefficient is

$$
4R_{ij}=-2p_a C^a{}_{ij}+2p_j C^a{}_{ia}
-C^a{}_{ab}C^b{}_{ij}+C^a{}_{jb}C^b{}_{ia}.
$$

The harmonic-gauge reduction adds $p_iH_j+p_jH_i$ to this expression. The additional product $-C^a{}_{ij}H_a$ vanishes because each contributing $H$ on a lower mode is zero. This is checked exactly as the algorithm proceeds. With the current mode temporarily zero, call this reduced source $F_{ij}$. Its missing linear term is $2p^2 g_{ij}$, giving the update $g_{ij}=-F_{ij}/(2p^2)$ for modes of orders two through six. The checker verifies the vanishing of the full Ricci tensor and harmonic condition on these modes. On the seven-leg mode, $p^2=0$. Check the contracted Bianchi identity there and contract $-F/2$ with the last polarization in the transverse spatial screen.

The computation scales wave components and momenta to integers, propagates a common denominator per subset, then removes the product of the eight wave scales and the square of the momentum scale. The Einstein tree is multilinear in the waves and of momentum degree two. A signed Walsh-Hadamard transform converts the real and imaginary basis to all helicity choices.

Two reference values from #729 and all MHV and conjugate MHV amplitudes are checked via the Hodges determinant in the stated spinor gauge. The optional extra-root test reruns the current computation amputating legs 1 and 3 in addition to leg 8. Both full tables coincide. The optional modular check reconstructs the pinned phase-cycle panels from the computed pure amplitudes and contacts and matches all 300 values modulo $109^3$.

## 7. A strict gap to the fractional design problem

Consider the relaxation allowing positive weights $w_i$ on admissible settings, totaling $n$ on fixture 1 and $11-n$ on fixture 2. Its information matrix is $\sum_i w_i g_i g_i^{\mathsf T}$, where $g_i$ denotes the gradient as a column vector. The square root of the smallest eigenvalue is the smallest singular value of the matrix with rows $\sqrt{w_i}g_i^{\mathsf T}$. The exact examples in [relaxations.json](relaxations.json) give these strict lower bounds on the relaxed value.

| Fixture weights | Numbers of settings | Lower bound |
|---|---|---|
| 8 and 3 | 3 and 10 | 0.0069028 |
| 8 and 3 | 8 and 3 | 0.0067609 |
| 7 and 4 | 7 and 4 | 0.0067306 |

These examples use unequal weights. They only address relaxations. To check them, let $k=10^{15}$ as before, and put $R_{ij}=\lfloor k g_{ij}\rfloor$. Each weight is a positive integer $b_i$ divided by a common $d$. Because $\sum w_i=11$, the weighted rounding error in Frobenius norm is at most $11/k$ even with thirteen rows. For the corresponding tabulated value $t$ the verifier checks positive definiteness of
$$
 R^{\mathsf T}\operatorname{diag}(b_i)R-d(kt+11)^2 I
$$
by exact integer elimination.

Write $\Lambda_{\mathrm{frac}}$ for the supremum when weights on the two fixtures have totals 8 and 3, with arbitrary finite support. Sections 1–5 and the first weighted witness imply
$$
 \Lambda_{\mathrm{frac}}>0.0069028>1.001\cdot0.006895>1.001\,\Lambda.
$$
In particular an upper bound valid for this fractional problem cannot close the requested 0.1% enclosure, even with a globally optimal eleven-rate panel.

For example, take any $Q\succeq0$ with $\operatorname{tr}Q=1$ and suppose one proves $g^{\mathsf T}Qg\le C_f$ on each fixture. Then $\sqrt{8C_1+3C_2}$ is also an upper bound on the fractional problem. Optimizing over all such $Q$ cannot overcome the strict gap just proved. The simplex argument in Section 5 avoids this limitation through the individual bounds $u_i\le1$.

## 8. Search versus verification

An inverse-Schatten objective with increasing powers guided local L-BFGS searches, followed by perturbations and row replacement. The Gram data came from alternating projection steps on an affine coefficient space and the positive semidefinite cone with a trace penalty. These procedures only find candidate certificates. Their convergence and the floating-point singular values play no role in the proof.
