# A quantitative exclusion radius for independent complex edge weights

This note extends the [local rigidity result](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90066/tangent/rigidity.md) for a single copy and scalar entries. The scope of the new radius is narrower than that of the qualitative result.

**Claim.** Let $A$ be the adjacency matrix of any 108-point induced subgraph of $Q^-(5,3)$ and put $F=I-A/2$. Let $H$ be any Hermitian matrix with diagonal one, supported on the diagonal and edges. Define
$$
d=\min_{D} \|H-DFD^*\|_F,\qquad L(X)=\operatorname{Tr}\sqrt{|X|},
$$
where $D$ runs over diagonal unitaries. The norm counts both orientations of each edge. If $0<d\le3/4$, then $L(H)>L(F)$. In fact the estimate below gives
$$
L(H)-L(F)\ge 0.82\sqrt{0.163 d}-(0.35+0.03d)d.
$$
Thus throughout the closed ball modulo phases, $L(H)^2/108>27.1>\vartheta(A)$. In particular no such fit yields a separation via the trace square-root certificate of [Li, Proposition 9](https://arxiv.org/abs/2612.15316v1). This does not bound arbitrary fits outside the ball, other certificate methods or the entanglement-assisted capacity from below.

## 1. Uniform spectral compression

Use the [four-deletion proof](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90066/proof.md) and its certificate data for the following facts. The nonzero eigenvalues of $F$ are $-s$ with $s\ge121/9$ and $6-d_i>17/5$ for $1\le i\le21$, with $d_i\ge0$ and $\sum d_i^2\le27/4$. The same proof gives $L(F)^2/108>27.1$ and $\vartheta(A)<27.045$. The [original verifier](../../verify.py) checks the deletion coverage, dual matrices and numerical estimates.

By compactness choose a nearest diagonal conjugate, and conjugate back so $H=F+E$ with $\|E\|_F=d$. The first derivative of squared distance along the orbit vanishes. Hence $E$ is orthogonal in the real Frobenius inner product to all $i[Z,F]$ for real diagonal $Z$. Orient each edge by index and let $U$ have columns $e_i-e_j$ for the oriented edges $ij$. In the normalized imaginary skew basis $i(e_i e_j^T-e_j e_i^T)/\sqrt2$ the imaginary coefficient vector $y$ therefore satisfies $Uy=0$.

Let $P$ project onto $\ker F$. We claim that
$$
 \|PEP\|_F\ge 0.32 d. \tag{1}
$$
For the full 112-point graph with adjacency $A_0$, the kernel projector is $K=(140I+14A_0-5J)/168$ by its three eigenvalues. With retained set $R$ and deleted set $S$, take
$$
 P=K_{RR}-K_{RS}K_{SS}^{-1}K_{SR}.
$$
Indeed this is the restriction of the orthogonal projection onto the full kernel with deleted coordinates zero. Its image lies in the smaller kernel and its trace is 86, equal to the nullity. The script checks invertibility and trace exactly.

Round $P$ entrywise to $Q$ on a grid of step $2^{-20}$. Then $\|P-Q\|_{op}\le\epsilon=108/2^{21}$. In the orthonormal symmetric and imaginary skew edge bases, the quadratic form $\langle E,QEQ\rangle$ has respective matrices
$$
 G^\pm_{ij,kl}=Q_{ik}Q_{jl}\pm Q_{il}Q_{jk}.
$$
There are no real-imaginary cross terms. The CPU verifier checks for all 34 rooted representatives
$$
 G^+\succeq(108/1024)I,\qquad G^-+U^TU/32\succeq(108/1024)I.
$$
The extra term vanishes on $y$. Replacing $Q$ by $P$ costs at most $\epsilon(2+\epsilon)d^2$ by the operator norm bound. Since $\langle E,PEP\rangle=\|PEP\|_F^2$, this proves (1).

For replication, cpu_gram.py scales both shifted Gram matrices by $2^{40}$ and forms them in integer arithmetic. A floating Cholesky factor after an additional diagonal shift is rounded to an integer matrix $B$. The verifier checks that subtracting $BB^T$ from the original shifted integer matrix leaves positive diagonal and strict row diagonal dominance. The dot products use binary64 on integer inputs, with every absolute partial sum bounded by $1566\cdot2^{42}<2^{53}$ for ordinary dot-product multiplication. A separate GPU calculation in gram.py uses adaptive shifts, all at least 108 in units of $1/1024$. The CPU check uses the same fixed shift for every case and does not read GPU output.

The [second CPU implementation](../review/radius/README.md) constructs the projector from independent columns of $2I-A$ and uses integer scalar products for the residual. It checks all 68 cases without a floating-point multiplication assumption for the residual.

## 2. Lower bound on the small eigenvalues

Write $m=17/5$. By Weyl's inequality the 22 leading eigenvalues in absolute value have magnitude at least $m-d$, and the others at most $d$. Write $H=T+W$ for these two spectral parts. Put $a=\|PEP\|_F/d\in[0.32,1]$. If the leading eigenvectors are columns of $V$ with diagonal eigenvalue matrix $\Lambda$, then $PEV=PV\Lambda$ since $PF=0$. Consequently
$$
 PTP=(PEV)\Lambda^{-1}(PEV)^*,\qquad
 \|PTP\|_F\le\frac{\|PE\|_F^2}{m-d}
 \le\frac{(1+a^2)d^2}{2(m-d)}.
$$
The last inequality uses equality of the norms of the two off-diagonal blocks of Hermitian $E$. It follows that
$$
 \|W\|_F\ge d\left(a-\frac{(1+a^2)d}{2(m-d)}\right)>0.163d.
$$
The bracket increases in $a$ and decreases in $d$ over the stated ranges. Thus $L(W)\ge\sqrt{\|W\|_F}>\sqrt{0.163d}$.

## 3. Controlling the leading eigenvalues

Pair the 22 leading signed eigenvalues with their counterparts $\lambda_i$ in $F$ in algebraic order, and denote their changes by $z_i$. The remaining eigenvalues pair with zeros. By Hoffman–Wielandt, $\sum z_i^2\le d^2$. Also $\sum z_i=-\operatorname{Tr}W$ by the equal diagonals. For $g(t)=\sqrt{|t|}$, the Taylor remainder on each leading segment has magnitude at most $0.03z_i^2$, since $|t|\ge m-3/4$.

Set $c=1/(2\sqrt6)<0.205$. The negative eigenvalue contributes $|g'(-s)-c|<0.342$. For each positive eigenvalue the derivative differs from $c$ by
$$
 \frac{d_i}{2\sqrt{6-d_i}\sqrt6(\sqrt{6-d_i}+\sqrt6)}\le0.026d_i.
$$
Therefore $\|(g'(\lambda_i)-c)_i\|_2<0.35$. Cauchy–Schwarz and $|\operatorname{Tr}W|\le\sqrt d L(W)$ give
$$
 L(H)-L(F)\ge(1-c\sqrt d)L(W)-0.35d-0.03d^2.
$$
Since $1-c\sqrt d>0.82$ and $0.82^2\cdot0.163>(3/4)(0.35+0.03\cdot3/4)^2$, the claimed strict bound follows. The scalar comparisons are checked with rational arithmetic by constants.py.
