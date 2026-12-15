# A barrier for the four-vertex deletion route to PC-90066

## Result

[Problem PC-90066](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012) asks for the smallest graph separating finite-dimensional entanglement-assisted Shannon capacity from the Lovász theta function. The proposal gives an upper bound of 109 by deleting three vertices from the 112-point elliptic quadric. Here we take the next step of deleting **any four vertices**. We prove an obstruction to extending the fitting-matrix method of [Li, Proposition 9](https://arxiv.org/abs/2612.15316v1), including its block and strong-power variants.

Let $H$ be any induced subgraph of $Q^-(5,3)$ on $n=108$ vertices, with adjacency matrix $A$. Then
$$
\vartheta(H)<27.045,
\qquad
\frac{1}{n}\big(\operatorname{Tr}|I-A/2|^{1/2}\big)^2>27.1.
$$
Moreover, **every certificate in the family below has cost greater than $27.1$ per use**. This includes all affine fits $I-tA$, optimization of their factorizations, all scalar edge-pattern fits on arbitrary strong powers, and all matrix-valued edge-pattern fits on those powers for every finite Schatten parameter $1\le p<\infty$.

This rules out a method for obtaining a smaller witness. It leaves open the values of $O(H)$, $\Theta_*(H)$, and the minimum order in the problem. In particular there could be a successful fit distinguishing individual edges or a successful graph outside this deletion family.

## The certificate family

Fix $1\le p<\infty$ and $k\ge1$ and let $N=n^k$. For each vertex $x$ of the strong power $H^{\boxtimes k}$ let $U_x,V_x$ be contractions from a common finite-dimensional space into the target and source spaces of a matrix $S$, respectively. Write $U,V$ for the horizontal stacks. Suppose
$$
U^*SV=\sum_{D\subseteq[k]} A_D\otimes B_D,
\qquad A_D=\bigotimes_{i=1}^k\begin{cases} A & i\in D,\\ I & i\notin D.\end{cases}
$$
The matrices $B_D$ are arbitrary square complex matrices of the common size with $B=B_\varnothing\ne0$. The $(x,y)$ block thus vanishes for a nonadjacent distinct pair, and otherwise depends only on the coordinates in which the pair differs. The diagonal block is always $B$.

We bound the cost $C_p=\|S\|_p^p/\|B\|_p^p$ from below, with Schatten norms. In Li's projection formulation, choose $U_x=V_x$ isometries onto the projection ranges and $S$ Hermitian. Then $C_p$ is the objective, when the displayed block condition holds. We permit two different stacks for the algebraic inequality. We do not need a capacity interpretation of every such stack. A scalar fit $F=K^*SK$ with diagonal one and nonzero entries allowed on edges fits this formulation if the edge-pattern condition holds. Divide the columns of $K$ by their maximum length. The resulting cost is exactly $\|S\|_p^p\max_x\|Ke_x\|^{2p}$.

## Spectrum and the numerical margin

The quadric adjacency matrix $A_0$ satisfies $A_0^2=20I-8A_0+10J$ and has row sum 30. These identities are checked directly in the verifier. Its spectrum is $30,2,-10$ with multiplicities $1,90,21$ by taking traces. Thus $I-A_0/2$ has eigenvalues $-14,0,6$ with the same multiplicities.

Write $e$ for the number of edges induced on the four deleted vertices. The remaining graph has $1560+e$ edges. By interlacing, $F=I-A/2$ has at most one negative eigenvalue and at most 21 positive eigenvalues, each at most six. Its least eigenvalue $-s$ satisfies
$$
s\ge s_e=121/9+e/108
$$
by the constant-vector Rayleigh quotient. Since $\operatorname{Tr} F=108$ there must be 21 positive eigenvalues, say $6-d_i$. From $\operatorname{Tr}F^2=888+e/2$ we obtain
$$
\sum d_i=18-s\le41/9,
\qquad \sum d_i^2=348-12s-s^2+e/2\le27/4.
$$
The last bound follows by substituting $s_e$ and checking $0\le e\le6$. Hence $6-d_i>17/5$. The identity
$$
\sqrt{6-d}=\sqrt6-\frac{d}{2\sqrt6}-\frac{d^2}{2\sqrt6(\sqrt6+\sqrt{6-d})^2}
$$
gives, using $r=244948/100000<\sqrt6$ and $u=1843/1000<\sqrt{17/5}$,
$$
L=\operatorname{Tr}|F|^{1/2}>
21r+11/3-\frac{41/9}{2r}-\frac{27/4}{2r(r+u)^2}>\sqrt{108\cdot27.1}.
$$
All comparisons are rational after squaring positive quantities.

## Why changing the fit or taking powers does not close the gap

Let $q=p/(p+1)$ and $\tau_q(X)=\operatorname{Tr}|X|^q$. For $0<q<1$ this is subadditive. Indeed $\sum_i\min(t,s_i(X))$ for singular values $s_i$ equals the minimum of $\|X-Z\|_1+t\,\operatorname{rank}Z$ by singular value truncation. The expression is subadditive by the triangle and rank inequalities. Integrating against $q(1-q)t^{q-2}\,dt$ gives the claim.

The adjacency spectrum has 86 copies of 2 and 22 other eigenvalues. Of these, 21 are negative and one is positive, at most 30. Their absolute values divided by two sum to at most 116 by the trace identity. Therefore, for $1/2\le q\le12/13$,
$$
P_q=\sum_{\lambda\ne2}|\lambda/2|^q\le22^{1-q}116^q.
$$
For an affine matrix pencil $M(x)$, use $M(\lambda)=(1-\lambda/2)M(0)+(\lambda/2)M(2)$. Subadditivity bounds the loss in each of the 22 terms by $|\lambda/2|^q\tau_q(M(2))$. Write $L_q=\sum_\lambda |1-\lambda/2|^q$. Retaining the 86 equal terms also as a separate lower bound yields
$$
\sum_\lambda\tau_q(M(\lambda))
\ge\max\left\{86\tau_q(M(2)),\, L_q\tau_q(M(0))+(86-P_q)\tau_q(M(2))\right\}
\ge\min(1,86/P_q)L_q\tau_q(M(0)).
$$
For $P_q>86$ the second step follows by averaging the two lower bounds with respective weights $1-86/P_q,86/P_q$. For smaller $P_q$ use the second alone.

The rank of $F$ is exactly 22. Define
$$
R_q=n(L/n)^{2(1-q)},\qquad G=(271/220)^{2q-1}.
$$
Applying the power-mean inequality to the 22 nonzero singular values gives
$$
L_q\ge 22(L/22)^{2q}
=R_q\left(\frac{L^2}{22n}\right)^{2q-1}
\ge R_q G.
$$
Since $1/2\le q\le12/13$ and $(116/22)(220/271)^2>1$, the estimate for $P_q$ yields
$$
P_q/G \le 22(116/22)^q(220/271)^{2q-1}
\le K=22(116/22)^{12/13}(220/271)^{11/13}<86.
$$
The last strict inequality follows by raising to the thirteenth power and checking
$22\cdot116^{12}\cdot220^{11}<86^{13}\cdot271^{11}$.
Thus $G\ge1$ absorbs the entire loss, giving a spectral sum at least $R_q\tau_q(M(0))$.

### Large Schatten exponents

For $12<p<\infty$ put $\delta=1-q\in(0,1/13)$ and take
$$
 R_q=108-135\delta.
$$
We prove the same pencil estimate $\sum_\lambda\tau_q(M(\lambda))\ge R_q\tau_q(M(0))$ using two interpolation points. The 22 exceptional eigenvalues are $2P$ and $-2a_i$ for $1\le i\le21$, where $P=s+1\in[14,15]$ by interlacing and the Rayleigh bound, $0<a_i\le5$, and $A=\sum_i a_i=86+P$. Put
$$
 D=\sum_i a_i^q,\quad U=P^q,\quad
 X=\tau_q(M(0)),\quad Y=\tau_q(M(2)),\quad V=\tau_q(M(2P))/U,
 \quad S_-=\sum_i\tau_q(M(-2a_i)).
$$
The full sum is $86Y+UV+S_-$. Since $PM(2)-M(2P)=(P-1)M(0)$, subadditivity gives
$$
 Y+V\ge (1-1/P)^q X\ge (13/14)X.
$$
Let $B_0=21+A$ and $C_0=21+A/P$. Interpolate each $M(-2a_i)$ from zero and either $2$ or $2P$. The two resulting inequalities are
$$
 S_-\ge B_0(1-2\delta)X-DY,\qquad
 S_-\ge C_0(1-\delta/2)X-DV.
$$
Indeed $(1+a_i)^q\ge(1+a_i)(1-\delta\log6)$ and the other estimate uses $\log(1+5/14)<1/2$. The inequalities $\log 6<2$ and $\log 15<3$ follow from the exponential series. In particular $U\ge P(1-3\delta)$. Concavity of the power $q$ gives
$$
 D\le A(21/A)^\delta\le A(1-4\delta/3).
$$
For the last step bound $(21/100)^\delta$ by its chord on $[0,1/13]$, using $21\cdot39^{13}<100\cdot35^{13}$ at the right endpoint.

Use weight $t=P/A-2\delta/3$ on the second bound for $S_-$ and $1-t$ on the first. We have $2/25\le t\le3/20$. In the full sum the coefficients remaining on $Y,V$ satisfy
$$
\begin{aligned}
86-(1-t)D &\ge (86\cdot4/3-101\cdot2/3)\delta\ge34\delta,\\
U-tD &\ge [-15\cdot5/3+(2/3)100(1-4/39)]\delta\ge34\delta .
\end{aligned}
$$
At the same time $(1-t)B_0+tC_0=108+(2\delta/3)(B_0-C_0)$, where $B_0\le122$, $C_0\le29$ and $B_0-C_0\ge92$. Combining these bounds, the full sum is at least
$$
\left[108+\delta\left(\frac{184}3-\frac{23}{25}\,244-\frac3{20}\frac{29}2+34\frac{13}{14}\right)\right]X
\ge (108-135\delta) X.
$$
Finally,
$$
 R_q/108=1-5\delta/4 > (271/1080)^\delta .
$$
Use the chord of the exponential on $[0,1/13]$ once more. Its right endpoint is strictly below $47/52$ because $271\cdot52^{13}<1080\cdot47^{13}$, and $\delta>0$.

### From a one-coordinate estimate to all strong powers

Diagonalize the adjacency matrices in all $k$ tensor positions. The resulting direct-sum blocks are a multiaffine matrix polynomial evaluated on the spectral grid, with value $B$ at the origin. Applying the last inequality successively in each variable gives $\tau_q(U^*SV)\ge R_q^k\tau_q(B)$.

To retain the right scaling for arbitrary block dimension, take a singular value decomposition $B=W\Sigma Z^*$ and replace every $U_x,V_x$ by $U_x W\Sigma^{p/2},V_x Z\Sigma^{p/2}$, obtaining stacks $U',V'$. The transformed constant block is $\Sigma^{p+1}$, and the squared Hilbert–Schmidt norms of either new stack are at most $N\|B\|_p^p$. By the Schatten product inequality, valid also for $q<1$,
$$
R_q^k\|B\|_p^p\le\tau_q(U'^*SV')
\le(\|U'\|_2\|S\|_p\|V'\|_2)^q
\le(N\|B\|_p^p\|S\|_p)^q.
$$
For the middle inequality, the products of the largest $j$ singular values of the product are bounded by the corresponding products for the factors, by operator-norm submultiplicativity on exterior powers. Weak log-majorization then bounds the sum of $q$th powers by the sum for the termwise products. Ordinary Hölder with exponents $2/q,p/q,2/q$ finishes the argument.

Taking the $1/q$ power, using $p/q-p=1$ and cancelling the positive common factor gives
$$
\|S\|_p/\|B\|_p\ge R_q^{k/q}/N.
$$
Raising to $p/k$, with $p/q=p+1$ and $(1-q)(p+1)=1$, gives
$$
C_p^{1/k}\ge n(R_q/n)^{p/q}>27.1.
$$
For $1\le p\le12$ the middle quantity is $L^2/n$. For larger $p$ use the strict chord bound above and $p/q=1/\delta$.

## Exact theta verification

[verify.py](verify.py), [orbits.py](orbits.py) and [dual.json](dual.json) form a standalone certificate. Run `python3 verify.py` with assertions enabled. No numerical libraries are needed. The optional [produce.py](produce.py) used NumPy, SciPy, CVXPY and SCS to discover proposed integer edge weights. No solver output is trusted without verification.

The 112 vertices are the nonzero projective zeros of $f(a,b,c,d,e,g)=ab+cd+e^2+g^2$ over $\mathbb F_3$, normalized to first nonzero coordinate one and ordered lexicographically. Distinct vertices are adjacent when the polar form $b_f$ vanishes. For $f(z)\ne0$ the map $v\mapsto v-b_f(v,z)z/f(z)$ preserves $f$, so its projective permutation is a graph automorphism. Any vertex can be sent to vertex zero by one or two such reflections. The verifier constructs these maps and checks their action. It then partitions the triples of other deleted points under reflections fixing vertex zero. The 34 computed rooted classes cover all $\binom{112}4=6,210,820$ deletions. Minimality of this list is immaterial.

For each representative, assign the supplied integer weights to the remaining undirected edges in lexicographic order, zero elsewhere, yielding a symmetric matrix $Y$. The verifier checks positive definiteness of
$$
270450 I+Y-10000 J
$$
by fraction-free elimination with positive pivots and exact division at every step. For any theta-feasible $X\succeq0$ with trace one and zeros on edges, taking the trace product gives $\langle J,X\rangle<27.045$. Compactness of the feasible set yields the strict upper bound. This completes the obstruction.
