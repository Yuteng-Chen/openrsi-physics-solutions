# A finite certificate for the two-ended vector equation

Let $W_n$ be the independent binary words on a path of length $n$, including the empty word for $n=0$. Extend coefficient vectors by zero on invalid words. If $Z_n[x,y]=[y\subseteq x]$, $J_n[x,x]=(-1)^{|x|}$ and $R_n[x,x]=z^{|x|}$, then
$$
T_n=Z_nJ_n Z_n^{\mathsf T}R_n,\qquad
T_n[x,y]=[x\cap y=\varnothing]z^{|y|}.
$$
The second identity is inclusion-exclusion on $x\cap y$. In particular $T_n$ is invertible when $z\ne0$.

Define $S_n a(x)=[x_1=0](T_n a)(x_{3:n+2})$ on $W_{n+2}$. Write $U_n a$ for the vector with slices $a$ on suffix $01$, $-za$ on $00$, and zero on $10$. For the left insertion $J_L(1)$ with initial pair $00$ weighted by $-1$ and $10$ weighted by $1$,
$$
Z_{m+2}J_L(1)J_m Z_m^{\mathsf T}R_m a=-S_m a .
$$
Indeed each tail subset contributes a factor $-1+[x_1=1]$ after summing the first two inserted coordinates. Hence the equation $Z_{m+2}^{-1}U_m a=\lambda J_L(1)J_m Z_m^{\mathsf T}R_m a$ reduces to
$$
U_m a=-\lambda S_m a,\qquad \lambda\ne0. \tag{1}
$$

## Necessary prefix spaces

Let $V_0=\mathbb C$, $V_1=\operatorname{span}\{e_0\}$. For $k\ge2$ put
$$
V_k=P_0 S_{k-2}V_{k-2}+P_1 S_{k-2}V_{k-2},
$$
where $P_i$ retains words ending in bit $i$. For any solution of (1) and any fixed suffix $s\in W_{m-k}$ (invalid suffixes give the zero vector), the vector $p\mapsto a(ps)$ belongs to $V_k$.

To prove this, take $k=0$ directly and use (1) on $ps01$ for $k=1$, where the right side vanishes if $p=1$. For $k\ge2$, fix $q=s01$ and write the input to $T_m$ as $uv$ with $|u|_{\rm len}=k-2$ and $|v|_{\rm len}=m-k+2$. By induction the vector
$$
h(u)=\sum_{v\in W_{m-k+2}}[v\cap q=\varnothing]z^{|v|}a(uv)
$$
belongs to $V_{k-2}$. The zero extension accounts for any invalid input seam. The output seam is allowed except when $p$ ends in $1$ and $q$ starts in $1$. Thus (1) gives $a(ps)=-\lambda(S_{k-2}h)(p)$ with an additional projection $P_0$ precisely when $q$ starts in $1$. This proves the claim, including $a\in V_m$.

## Necessary terminal tests

For $t=T_m a$, define
$$
(H_m a)(w)=t(w0)+z t(w1),\quad w\in W_{m-1},\qquad
(K_m a)(p)=[p_1=0]t(p_{3:m}01),\quad p\in W_m.
$$
Equation (1) on $00w0$ and $00w1$ gives $H_m a=0$. If $w$ ends in $1$, the second word is invalid and the first has suffix $10$, so both summands vanish. The slice $p01$ gives $K_m a=-a/\lambda$. In particular $a$ belongs to the kernel of the stacked operator
$$
\mathcal H_{m,d}=(H_m,H_m K_m,\ldots,H_m K_m^{d-1})^{\mathsf T}
$$
where the notation means vertical stacking of the displayed maps. Injectivity of this stack on $V_m$ suffices to exclude every nonzero solution for every nonzero $\lambda$.

## Exact polynomial check

The companion script `certificate.py` computes over $\mathbb Q[z]$. Its generators may span a larger space than $V_k$ at exceptional specializations. This is safe for the implication above.

The integer encoding uses the least significant bit for the first site. The subset sums implementing $T_m$ are the two zeta transforms in the first display, with the diagonal signs between them.

### Polynomial generators

For a matrix $A$ of generator columns the required invariant is $V_m(z)\subseteq\operatorname{im}A(z)$ at every admissible $z$. The routine `split` implements the two prefix projections in the recursion. In `reduce_cols`, swapping columns or subtracting a polynomial multiple of one from another preserves the specialized span. An identically zero column may be dropped. Dividing a column by a common polynomial factor can enlarge the span at roots of the factor but cannot shrink it, since the old column is a polynomial multiple of the new one. These operations establish the invariant by induction. Distinct leading positions alone do not prove independence at every specialization.

### Tests by minors and residue fields

For a fixed depth $d$, put $M=\mathcal H_{m,d}A$ and let $s$ be the number of columns in $A$. Any specialization at which $M$ has rank less than $s$ must annul every $s\times s$ minor.

1. The code chooses several square submatrices of $M$. The seeded shuffles and modular arithmetic on numerators at $z=1$ serve only to choose row indices and a column order. They supply no rank assumption. Each retained determinant is computed exactly over $\mathbb Q[z]$ by fraction-free elimination. An encountered zero pivot causes the candidate to be skipped, equivalently contributing zero to the gcd, regardless of its true determinant.
2. Take the gcd $g$ of the retained determinants and remove all factors $z$ and $z+1$. A unit proves full column rank throughout the desired domain. A zero gcd supplies no certificate. Otherwise every possible exceptional activity is a root of an irreducible factor $f$ of $g$ over $\mathbb Q$.
3. For each remaining $f$, the routine `relation` uses Gaussian elimination over the field $\mathbb Q[z]/(f)$. It normalizes each nonzero pivot with a modular inverse from the extended Euclidean algorithm. It tracks the column combinations and returns a dependence vector upon encountering a zero residual. If all columns pivot, the matrix has full column rank at every complex root of $f$ by the corresponding field embedding. Thus full rank of $M$ modulo every remaining $f$ completes the test, independently of the multiplicities in $g$.

### Saturation and retries

Before testing $M$ modulo the residual factors, the code checks whether the generators $A$ themselves lose rank. If $A v=0\pmod f$ with $v_j=1$, replace column $A_j$ by the polynomial column $b=Av/f$. In the implementation the combination starts with column $j$ and subtracts combinations of earlier columns only, so the selected representative has $v_j=1$ identically. The identity
$$
A_j=f b-\sum_{i\ne j}v_i A_i
$$
proves that this saturation step preserves or enlarges the specialized span, even at roots of $f$. The code reduces the updated columns and restarts the entire test at the same depth. If the generator columns are independent at these roots but the test columns are dependent, or if no nonzero minor was obtained, it tries a larger depth. A pass requires a completed full-rank test on the current generators. Full column rank of $M$ implies that $\mathcal H_{m,d}$ is injective on $\operatorname{im} A$ and therefore on $V_m$.

The certificate proves the exclusion only for those $m$ whose check terminates with PASS. This argument supplies no uniform cutoff or induction for larger $m$.

## Caution about the terminal slices

For $u\in W_{m-2}$ put $A(u)=a(u00)$, $B(u)=a(u10)$, $C(u)=a(u01)$. Applying $H_m$ on words ending in $0$ yields
$$
T_{m-2}((1+z)(A+zB)+zC)=0.
$$
For words ending in $1$ it gives $T_{m-3}$ applied to $v\mapsto A(v0)+zA(v1)+(1+z)B(v0)$ equal to zero, after substituting the preceding identity. These constraints alone do not force $B=0$. For example, at $m=3,z=-2$ take $a(000)=a(010)=1$ and $a(001)=1/2$ with the other entries zero. Then $a\in V_3$ and $S_3 a=-U_3 b$ for $b(000)=b(010)=b(001)=1$ and zero elsewhere. Here $a$ and $b$ are independent, so this is no counterexample to (1). It explains the need to preserve the scalar relation or use iterated terminal tests.
