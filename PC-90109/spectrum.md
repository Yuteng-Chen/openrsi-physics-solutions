# The optimal six-photon ratio and an unbounded sequence with one photon per port

[Pioge, Cerf and Novo, Sec. V, immediately after (73)](https://arxiv.org/pdf/2612.04308v1#page=12) ask whether the family in (58) optimizes the bunching enhancement for their Fourier interferometers when internal entanglement is allowed. We give a negative answer. We use their device and event throughout. We also give a finite formula for the optimum at every size. There is no claim here about the best interferometer among all devices.

* For six photons the exact optimum over all internal states in each finite common dimension $d\ge 2$ and all transmittances with positive baseline is $3^{1/5}$. The optimum restricted to two V photons is $(4/3)^{1/5}$. The [explicit three-V input](six/fock6.md) and its Fock calculation alone disprove optimality of (58).
* With $q+1$ photons, one at each occupied port, the attainable enhancement ratios are unbounded. A sequence achieves $(1+o(1))q/(e\log q)$. The [closed-form calculation](closed.md) gives a matching asymptotic upper bound. It says nothing about the size of the absolute event probability.
* Both constructions use **entangled** inputs. They leave open the product-state minimum in [PC-90109](https://github.com/OpenRSI-Foundation/physics-commons/issues/1237). The [five](five/five.md) and [six](six/proof.md) site proofs separately exclude product enhancement in the corresponding device families.

The ring weights before adjoining the auxiliary site were obtained in [Schubr's Theorem 11.6](https://research.luminaryoddities.org/LO-2026-0216/v/1/files/Permanent_On_Top_Vertex_Cover_Cycles_Girth_Circulants.pdf#page=40). The distance coefficients below use the same phase sum. See [the comparison](PRIOR_ART.md) for the exact overlap and the different six-site octahedral example.

## Spatial tensors and permutation operators

Let $q\ge4$, $n=q+1$, $z=\exp(2\pi i/q)$ and $0\le t<1$. The accepted columns are $h_A=(1,0)^T$ and $h_j=(\sqrt t,z^j)^T$, $0\le j<q$, with the auxiliary column scaled by $\sqrt{1-t}$ and ring columns by $1/\sqrt q$. The two resulting rows are orthonormal. Suppress the common probability factor $(1-t)/q^q$. Put $x=h_A\otimes h_0\otimes\cdots\otimes h_{q-1}$ with unscaled columns. Write $R(g)$ for the usual action permuting tensor sites, with output site $i$ taking input $g^{-1}(i)$. The unscaled acceptance operator on internal states is
$$
 W=\sum_{g\in S_n}\langle x,R(g)x\rangle R_{\rm int}(g).
$$
Indeed the permutation sum is $n!$ times the matrix element of the simultaneous symmetrizer in the projected spatial vector. Distinct occupied input ports give the normalization $n!$ before projection. Equivalently this is the operator of [the six-site proof](six/proof.md) with the permutation inverted in both factors.

For identical internal photons the accepted polynomial is $X\prod_j(\sqrt t X+z^jY)$. The mixed terms vanish and the squared norm is $q!(1+n t^q)$. We divide every eigenvalue below by this quantity for the enhancement ratio.

Mark the sites using the first spatial coordinate. The layer with $m=k+1$ marked sites has vector $t^{k/2}u_k$ in the space $V_m$ on $m$-subsets of $n$ sites. Up to a common phase its entries are
$$
 u_k(A\cup S)=z^{-\sum_{j\in S}j},\qquad |S|=k,\qquad u_k(B)=0\quad(A\notin B).
$$
Here $A\cup S$ abbreviates $\{A\}\cup S$. The layers are orthogonal and permutation invariant. The cyclic shift of ring labels acts on $u_k$ by $z^k$.

## A short decomposition argument

For clarity the needed facts about the subset spaces are derived here. The raising map $U$ sends a basis subset to the sum of its one-element extensions. Its adjoint $D$ deletes one element. Counting two-step walks on layer $j$ gives $DU-UD=(n-2j)I$. Hence $U$ is injective below the middle layer. For $r\le n/2$ the kernel $K_r$ of $D$ in $V_r$ has dimension
$$
 d_r=\binom nr-\binom n{r-1},
$$
where a negative lower index gives zero. If $v\in K_r$, then
$DU^a v=a(n-2r-a+1)U^{a-1}v$ by induction. Thus the subspaces $U^{m-r}K_r$, $0\le r\le\min(m,n-m)$, are nonzero isomorphic copies of $K_r$ in $V_m$. They are orthogonal by moving powers of $U$ to the other side as $D$ and their dimensions sum to $\binom nm$.

They are irreducible and inequivalent over $\mathbb C$. Indeed a commuting matrix on $V_m$ is constant on ordered pairs with a fixed intersection size, so the commutant has dimension $1+\min(m,n-m)$. The orthogonal projections already span that many independent operators. Any invariant splitting or equivalence between two different summands would give another one. Taking the middle layer includes all $K_r$. These representations have real orthonormal bases, and normalized raising maps identify copies isometrically.

Write $c_{k,r}$ for the squared norm of the projection of $u_k$ onto the copy of $K_r$ in layer $m=k+1$. The nonzero eigenvalues of $W$ divided by $q!$, ignoring multiplicities, are
$$
 1+n t^q,\qquad a_{k,r} t^k,\qquad
 a_{k,r}=\frac{n c_{k,r}}{d_r},\quad
 0\le k<q,\quad 1\le r\le\min(k+1,q-k).
 \tag{1}
$$
Omit zero terms. To see this, apply finite-group matrix coefficient orthogonality to the formula for $W$. In one real irreducible block the coefficient of a projected vector $v$ yields $(n!/d_r)\bar v v^T$. This follows by averaging conjugates of matrix units, which by irreducibility gives their normalized trace times the identity, and gives zero between inequivalent blocks. Hence internal representations absent from the spatial tensor have zero eigenvalue. Within an irreducible block the nonzero projected vectors from distinct layers are orthogonal after identification, since they have distinct cyclic eigenvalues. Only $k=0,q$ have the same character, and the $k=q$ layer is trivial. The two trivial contributions give the identical-photon eigenvalue. All the other blocks already occur for two internal levels, since binary words of fixed weight give the subset modules. Thus increasing internal dimension cannot raise the optimum.

## Computing all coefficients with rational arithmetic

For a fixed $k<q$ the weighted sum of ordered pairs of support subsets at distance $\ell$ (exchanging $\ell$ sites), with weight $\bar u_k(B)u_k(C)$, is
$$
 b_\ell=(-1)^\ell\frac q{q-\ell}\binom{q-\ell}{\ell}\binom{q-2\ell}{k-\ell},
 \quad 0\le\ell\le\min(k,q-k).
$$
Choose the common ring sites after the two differences. The phase sum for the differences is the coefficient of $X^\ell Y^\ell$ in $\prod_{j=0}^{q-1}(1+Xz^j+Yz^{-j})$. This is the determinant of $I+XP+YP^{-1}$ with $P$ a cyclic shift. Except for the two oriented full cycles, a contributing permutation is a set of disjoint adjacent transpositions. Each contributes $-XY$. The number of $\ell$-edge matchings on the cycle is $\binom{q-\ell}{\ell}+\binom{q-\ell-1}{\ell-1}$, by separating matchings according to use of the wrap edge. This proves the formula including $\ell=0$.

For $j=0,\ldots,\min(m,n-m)$, sum $u_k$ over supersets of each $j$-set and take the squared norm. Counting the common $j$-sets, then using $D^{m-j}/(m-j)!$ and the raising identity above, gives respectively the two sides of
$$
 \sum_\ell b_\ell\binom{m-\ell}j
 =\sum_{r=0}^j \binom{m-r}{j-r}\binom{n-j-r}{m-j}\,c_{k,r}.
 \tag{2}
$$
The diagonal coefficient is positive. This triangular computation uses no numerical eigenvectors. The maximum of $a t^k/(1+nt^q)$ for $0<k<q$ occurs at $t^q=k/[n(q-k)]$. Its $q$th power is
$$
 \left(a\frac{q-k}{q}\right)^q \left(\frac{k}{n(q-k)}\right)^k.
 \tag{3}
$$
For $k=0$ take $t=0$. Compare these numbers with one to find the exact global optimum. See [spectrum.py](spectrum.py). The independent [closed-form calculation](closed.md) gives the coefficients directly. The [comparison script](compare.py) checks both expressions exactly for $4\le q\le100$.

## Six sites

For $q=5$ the entries of (1) other than the symmetric one are as follows, before division by $1+6t^5$.

| $k$ | $r=1$ | $r=2$ | $r=3$ |
|---|---|---|---|
|0|1|||
|1|$3t/2$|$5t/2$||
|2|$t^2$|$10t^2/3$|$5t^2$|
|3|$3t^3/2$|$35t^3/6$||
|4|$6t^4$|||

Equation (3) gives maximum fifth power $3$ at $(k,r)=(2,3)$ and $4/3$ if restricted to $r\le2$. A two-V sector contains exactly the latter set of representations and the symmetric line. This agrees with the sector calculation in the paper. [blocks6.py](six/blocks6.py) checks the spectrum separately on the balanced 20-word block over the fifth cyclotomic integers. It verifies mutually annihilating Hermitian coefficient operators, except for the shared symmetric line at powers zero and five. The annihilating polynomials and power traces establish the eigenvalues and multiplicities of each coefficient. [fock6.py](six/fock6.py) checks the attaining input without the permutation decomposition.

## An explicit branch for arbitrarily many photons

Let $1\le k\le(q-1)/2$, $m=k+1$. On $V_m$ the projector onto $K_m$ has entries at distance $\ell$ given by
$$
 P_\ell=\frac{d_m}{\binom nm}\frac{(-1)^\ell}{\binom{n-m}\ell}.
$$
Indeed the diagonal is fixed by the trace. Applying $D$ to any column gives $(j+1)P_j+(n-m-j)P_{j+1}=0$ on a row with $m-1-j$ common sites, for $0\le j<m$. This determines all entries. The normalized internal word vector proportional to $\overline{P u_k}$ attains the corresponding eigenvalue, by the real matrix coefficient argument above. Its squared normalization before rescaling is $c_{k,m}>0$. Explicitly,
$$
 a_{k,m}=\frac n{\binom nm}\sum_{\ell=0}^k
 \frac{q(q-\ell-1)!}{(k-\ell)!(q-k)!}
 =\frac{q(k+1)}{q-k}.
$$
The sum follows from the formula for $b_\ell$ with $n-m=q-k$ and the hockey-stick identity. At its maximizing transmittance the ratio is
$$
 (k+1)\left(\frac{k}{(q+1)(q-k)}\right)^{k/q}.
$$
For $q=15,k=7$ its fifteenth power exceeds $2^{15}$. For $k=\lfloor q/\log q\rfloor$ and sufficiently large $q$, the logarithm of the power factor tends to $-1$ since $\log(k/(q-k))=-\log\log q+o(1)$. This gives the claimed asymptotic sequence with a single photon per occupied port and two internal levels. Neither preparation efficiency nor sample complexity is claimed.

