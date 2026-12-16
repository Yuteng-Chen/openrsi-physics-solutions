# Closed spectrum and optimal asymptotic enhancement on the Fourier ring with a pole

We use the interferometer of [Pioge, Cerf and Novo, Section V](https://arxiv.org/pdf/2612.04308v1#page=10), with exactly one photon per occupied port and no postselection beyond the specified event. The [six-photon example](six/fock6.md) answers the optimality question following their Eq. (73). This note gives the complete spectrum as a function of the transmittance. See [the alternative derivation](spectrum.md) for the optical normalization and triangular recursion, and [compare.py](compare.py) for exact comparisons. The asymptotic optimum concerns this family with arbitrary finite internal dimension, allowing entanglement. It imposes no efficiency guarantee on preparing the states or observing the event.

Let $q\ge2$, $n=q+1$, $\zeta=e^{2\pi i/q}$, and $G=V^*V$ for the columns
$$
 v_0=(1,0)^T,\qquad v_{a+1}=(\sqrt t,\zeta^a)^T,\quad 0\le a<q,\quad t\ge0.
$$
Use $U_\pi|b\rangle=|b_{\pi(1)},\ldots,b_{\pi(n)}\rangle$ with any fixed ordering of the sites and $M(G)=\sum_\pi (\prod_i G_{i,\pi(i)})U_\pi$. For any internal dimension at least two the **nonzero spectrum** of $M(G)/q!$, ignoring repetitions, consists of the nonzero entries of the following list.
$$
 1+nt^q,\qquad 1,\qquad a_{k,r}t^k,\qquad
 a_{k,r}=\frac{q\binom q{r-1}}{k(q-k)\binom qk}
 \big[(q+1)k-(r-1)(q-r+1)\big],
 \quad 1\le k<q,\quad 1\le r\le\min(k+1,q-k).
$$
See [the multiplicity calculation](proof/audit.md) for the dimension-dependent counts and zero eigenvalues. With one internal level, only the symmetric scalar is present. The first value is $\operatorname{per}(G)/q!$. Thus a two-level internal system suffices for the unrestricted optimum. A diagonal scaling $G\mapsto D^*GD$ multiplies the entire operator and permanent by $|\det D|^2$. For $0\le t<1$ one physical choice is $D=\operatorname{diag}(\sqrt{1-t},1/\sqrt q,\ldots,1/\sqrt q)$, since $VD$ has orthonormal rows. The ratios below compare arbitrary internal states with identical photons. They do not imply enhancement by product states.

The ring result used below is [Schubr's Theorem 11.6, Eq. (11b)](https://research.luminaryoddities.org/LO-2026-0216/v/1/files/Permanent_On_Top_Vertex_Cover_Cycles_Girth_Circulants.pdf#page=40). We give an alternative derivation via inclusion moments. The [prior-art comparison](PRIOR_ART.md) identifies the parameters. The extension to the device of Section V in Pioge, Cerf and Novo uses the subsequent step of adding the pole.

## Subset spaces and the Fourier blocks

On a ground set of size $N$, let $L_{j,m}$ have rows indexed by $m$-subsets and columns by $j$-subsets, with entries one for containment and zero otherwise. Use zero for out-of-range inclusion maps. Write $U$ for raising by a single element and $D_0=U^*$ for lowering. On level $j$, $D_0U-UD_0=(N-2j)I$ by counting. Hence raising is injective below the middle. For $r\le N/2$ the space $\mathcal H_r=\ker D_0$ has dimension $d_r(N)=\binom Nr-\binom N{r-1}$, with $\binom N{-1}=0$. Applying the commutator repeatedly gives
$$
 L_{r,m}=U^{m-r}/(m-r)!,\qquad
 \|L_{r,m}h\|^2=\binom{N-2r}{m-r}\|h\|^2\qquad(h\in\mathcal H_r).
$$
For $0\le r\le\min(m,N-m)$ these images are mutually orthogonal by lowering and their dimensions sum to $\binom Nm$. Each is an irreducible complex permutation-group module and they are pairwise inequivalent. Indeed a commuting matrix is constant on orbits of ordered pairs of $m$-sets, indexed by intersection size. Its algebra therefore has dimension $1+\min(m,N-m)$, already exhausted by the displayed orthogonal projections. The normalized inclusion maps identify the same module across levels using real orthonormal bases. The middle level contains all these types, so different indices also stay inequivalent across levels.

Put $x=\bigotimes_i v_i$. The permutation weight is $\langle x,U_\pi x\rangle$. Index a binary tensor word by the sites in its first component. Its amplitudes are supported in levels $m=k+1$, $0\le k\le q$, with the pole present. Up to a constant phase the level vector is $t^{k/2}\iota\psi_k$, where $\iota$ adjoins the pole and
$$
 (\psi_k)_K=\zeta^{-\sum_{a\in K}a},\qquad K\subseteq\{0,\ldots,q-1\},\quad |K|=k.
$$
Write $z_{k,r}$ for the coordinates of the $r$-projection of $\iota\psi_k$ in the identified level module on $n$ sites. Matrix coefficient orthogonality gives the block of $M(G)$ on every copy of that module as
$$
 \frac{n!}{d_r(n)}\sum_k t^k\overline{z_{k,r}}\,z_{k,r}^{\mathsf T}.
$$
Indeed the representation matrices in these bases are real orthogonal, and summing the products of two entries gives $n!/d_r(n)$ times the two index deltas. One may replace $\pi$ by $\pi^{-1}$ in both factors of the sum to use ordinary representations. Every other irreducible block vanishes. On the displayed vectors the one-step ring rotation acts by $\zeta^{-k}$ under the stated convention, so these coordinate vectors are orthogonal for different $k$, except possibly at $k=0,q$. The level with $k=q$ is trivial. At $k=0$ one subset has unit amplitude and its projections have squared norms $1/n$ at $r=0$ and $q/n$ at $r=1$. This yields the first two entries. A branch with $1\le k<q$ is attained by normalizing the complex conjugate of the corresponding projected vector in that level.

## Norms on the ring before adjoining the pole

Fix $1\le k<q$ and first use $N=q$. Define $b_j=\|L_{j,k}^*\psi_k\|^2$. If $\omega_\ell$ is the sum of the phase products $\bar\psi_K\psi_{K'}$ over ordered pairs at distance $\ell=k-|K\cap K'|$, then
$$
 \omega_\ell=(-1)^\ell\frac{q}{q-\ell}\binom{q-\ell}{\ell}\binom{q-2\ell}{k-\ell}.
$$
Indeed the two disjoint differences give the coefficient of $X^\ell Y^\ell$ in $\prod_a(1+X\zeta^a+Y\zeta^{-a})$. The common part gives the final binomial. With $\alpha+\beta=1$, $\alpha\beta=XY$, this product is $\alpha^q+\beta^q-(-X)^q-(-Y)^q$ by factoring each term as $(\alpha+X\zeta^a)(1+(Y/\alpha)\zeta^{-a})$. The coefficient follows by the recurrence for $\alpha^q+\beta^q$.

Rewriting the factorials in $\omega_\ell$ gives
$$
 \sum_j b_j u^j=\sum_\ell \omega_\ell(1+u)^{k-\ell}
 =\frac q{q-k}[X^k](1+(1+u)X)^{k-1}(1+uX)^{q-k}.
$$
To check the coefficient representation above, expand $(1+uX)^{q-k}$ as $((1+(1+u)X)-X)^{q-k}$ and collect the powers of $-X$. Expanding the same expression in powers of $u$ and using Vandermonde's convolution gives $b_0=0$ and
$$
 b_j=\frac q{q-k}\binom{k-1}{j-1}\binom{q-k+j-1}{j}\quad (1\le j\le k).
$$

At level $r\le\min(k,q-k)$ the projector onto $\mathcal H_r$ is
$$
 P_r=\sum_{j=0}^r\frac{(-1)^{r-j}L_{j,r}L_{j,r}^*}{\binom{q-r-j+1}{r-j}}.
$$
It acts identically on $\ker D_0$. Lowering the expression gives zero because the coefficients $p_j$ satisfy $(q-r+1-j)p_j+(r-j)p_{j+1}=0$. Indeed $D_0 L_{j,r}=(q-r+1-j)L_{j,r-1}+L_{j-1,r-1}D_0$ by counting. Thus if $w_r$ is the squared norm of the projection of $\psi_k$ onto $L_{r,k}\mathcal H_r$, the norm identity and composition of inclusions give
$$
 w_r=\frac1{\binom{q-2r}{k-r}}
 \sum_{j=1}^r\frac{(-1)^{r-j}\binom{k-j}{r-j}^2 b_j}{\binom{q-r-j+1}{r-j}}
 = d_r(q)\frac{q\binom{q-1}{r-1}}{(q-k)\binom{q-1}{k-1}}.
$$
Here $w_0=0$ and unavailable indices have weight zero. For instance $L_{r,k}L_{j,r}=\binom{k-j}{r-j}L_{j,k}$ by counting the intermediate sets. For the final equality divide the sum by $b_r$ and set $i=r-j$. With rising factorials the remaining sum is
$$
 \sum_{i=0}^{r-1}\frac{(1-r)_i(k-r+1)_i(-r)_i}
 {i! (q-2r+2)_i(k-q-r+1)_i}
 =\frac{(q-r-k+1)_{r-1}(q-r+2)_{r-1}}
 {(q-2r+2)_{r-1}(q-k+1)_{r-1}}.
$$
This is the [terminating Pfaff–Saalschütz identity](https://dlmf.nist.gov/16.4#E3). A short derivation is included below.

## Adding the pole

A ring component $L_{r,k}h$ with $h\in\mathcal H_r$ splits into levels of representation type $r,r+1$ on $n$ sites, in squared norm proportions
$$
 \frac{k-r+1}{q+1-2r},\qquad\frac{q-k-r}{q+1-2r}.
$$
To see this, extend $h$ by zero on subsets containing the pole, calling the result $\tilde h$. It is harmonic on $n$ sites. Also $\iota h-U\tilde h/(q+1-2r)$ is harmonic there by lowering. Apply $L_{r+1,k+1}$ on $n$ sites to this decomposition of $\iota h$. The type $r$ component is $(k-r+1)L_{r,k+1}\tilde h/(q+1-2r)$, giving the stated proportion by the norm identity. When two distinct ring types contribute to a common final type their images are orthogonal by inequivalence under ring permutations. Consequently
$$
 \|z_{k,r}\|^2=\frac{k-r+1}{q+1-2r}w_r+
 \frac{q-k-r+1}{q+3-2r}w_{r-1},
$$
where an unavailable first summand is omitted, including when $2r=q+1$. Substituting the formula for $w$ and multiplying by $n/d_r(n)$ gives $a_{k,r}$ above. In the boundary case $2r=q+1$ one has $k=r-1$ and the second summand alone gives $a_{k,r}=q$.

## Optimizing the ratio

The coefficients strictly increase with $r$ for fixed $k$. For $s=r-1\ge1$, the difference $a_{k,r}-a_{k,r-1}$ has the sign of
$$
 (q-2s+1)\big[(q+1)k-s(q-s+1)\big]>0
$$
since $s\le k$ and $r\le n/2$. At the largest allowable $r$, the coefficient is $q(k+1)/(q-k)$ for $k\le(q-1)/2$ and $q[1+(2k+1-q)/(k(k+1))]\le q+1$ for $k\ge q/2$. In the second case the inequality follows from $(q-k)(q-k-1)\ge0$.

The normalized branch $a_{k,r}t^k/(1+nt^q)$ peaks at $t^q=k/[n(q-k)]<1$. For $k\le(q-1)/2$ its best value is
$$
 (k+1)\left(\frac{k}{(q+1)(q-k)}\right)^{k/q}
 \le (k+1)e^{-k\log(q+1)/q}\le \frac{q e^{\log(q+1)/q}}{e\log(q+1)}.
$$
Choosing $k\sim q/\log q$ attains the asymptotic equivalent $q/(e\log q)$. For $k\ge q/2$ at the optimizing $t<1$ the value is bounded by $(q+1)t^{q/2}/(1+(q+1)t^q)\le\sqrt{q+1}/2$. The full optimum over this device family and arbitrary internal states is therefore asymptotic to $q/(e\log q)$.

## Finite sum identity used above

Let $m$ be a nonnegative integer and $d=1+a+b-c-m$. For generic parameters consider $P(z)=\sum_{i=0}^m(-m)_i(a)_i z^i/[i!(c)_i]$. The finite Vandermonde identity $P(1)=(c-a)_m/(c)_m$ follows by induction using Pascal's identity. Applying it also to the derivatives of $P$ gives the Taylor expansion at one
$$
 P(z)=\frac{(c-a)_m}{(c)_m}\sum_{j=0}^m
 \frac{(-m)_j(a)_j(1-z)^j}{j!(d-b)_j}.
$$
Apply the linear functional sending $z^i$ to $(b)_i/(d)_i$. By the same Vandermonde identity it sends $(1-z)^j$ to $(d-b)_j/(d)_j$. Thus the transformed sum equals $(c-a)_m(d-a)_m/[(c)_m(d)_m]=(c-a)_m(c-b)_m/[(c)_m(c-a-b)_m]$. Rational identity extends the result wherever the original and final denominators are nonzero. Take $m=r-1$, $a=k-r+1$, $b=-r$, $c=q-2r+2$.

## Exact regression

Run `python3 -B check_closed.py` with assertions enabled. This uses integer and rational arithmetic to verify the ring sums, the change upon adding the pole, the simplified coefficients and their monotonicity. A second calculation on all sites recovers each projection norm by triangular inversion of the inclusion moments. It covers 1,066 pairs $(q,k)$ and 11,676 branches with $2\le q\le40$ and $q\in\{50,60,80,100\}$. The general argument above is independent of these finite checks.
