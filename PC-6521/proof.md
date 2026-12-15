# Reflected wave fronts in ellipsoids with two distinct semiaxis lengths

## A partial result for Physics Commons PC-6521

Consider the ellipsoid
$$
 E=\{(x,y)\in\mathbb R^p\times\mathbb R^q:
 |x|^2/a^2+|y|^2/b^2<1\},\qquad
 0<a<b,\quad p,q\ge1,\quad p+q\ge3 .
$$
Launch unit-speed rays from $P\in E$ in all directions and reflect them specularly at the boundary. Write $W_t(P)$ for their positions at time $t$.

**Theorem.** For every $P=(x_P,y_P)$ with $|x_P||y_P|>0$,
$$
 \lim_{t\to\infty}\ \sup_{Q\in\overline E}
             \operatorname{dist}(Q,W_t(P))=0 .
$$
In particular the conclusion holds on an open dense, full-volume set of sources. This includes every prolate and oblate spheroid in dimension three. The two axis lengths can have arbitrary multiplicities in higher dimensions.

**Scope.** The method uses an open family of invariant tori that can be reached from the same source and whose projections cover any given generic target. The key calculation rules out constant frequencies for all nontrivial Fourier modes in physical time, even for highly eccentric ellipsoids. The conclusion concerns every sufficiently late time. It leaves open the general smooth strictly convex domain in [PC-6521](https://openrsi.foundation/openrsi-physics/#commons/p/PC-006521), and says nothing about the sources excluded by the theorem.

## 1. Reduction and coordinates

Fix a target $Q=(x_Q,y_Q)$ also having both blocks nonzero. In the first block choose a subspace of dimension $\min(p,2)$ containing $x_P,x_Q$, and do the same for the second block. The product of these subspaces is invariant under free flight and reflection. Indeed the boundary normal is parallel to $(x/a^2,y/b^2)$ and so belongs to the subspace at every impact there. Thus we only need to hit every neighborhood of $Q$ in the three cases $(p,q)=(2,2),(1,2),(2,1)$. We may use a different section for each target. Scaling all lengths and times by $1/\sqrt{b^2-a^2}$ makes the squared semiaxes $U$ and $U+1$, where $U>0$.

Use coordinates
$$
 x=\sinh\mu\,\sin\nu\,e_\phi,\qquad
 y=\cosh\mu\,\cos\nu\,e_\psi,\qquad
 R=\sinh^2\mu,\quad S=\sin^2\nu .
$$
Each two-dimensional block uses $e_\theta=(\cos\theta,\sin\theta)$ and its own azimuth. In a one-dimensional block replace $e_\theta$ by $1$ and omit its azimuth. Take $0<\mu\le\operatorname{arsinh}\sqrt U$. For $(2,2)$ take $0<\nu<\pi/2$. For $(1,2)$ take $-\pi/2<\nu<\pi/2$ so the first coordinate can change sign. For $(2,1)$ take $0<\nu<\pi$ so the last coordinate can change sign.

At each of $P,Q$, the equation $|x|^2/R+|y|^2/(R+1)=1$ has a unique root $0<R<U$ by strict decrease, and $0<S<1$. Direct differentiation gives the Euclidean metric
$$
 ds^2=(R+S)(d\mu^2+d\nu^2)+RS\,d\phi^2+(R+1)(1-S)\,d\psi^2 ,
$$
omitting absent angles. The wall is $R=U$.

## 2. A family of unit-speed billiard trajectories

Write $H$ for the geodesic Hamiltonian, so $2H$ is the squared speed. The cyclic momenta of $\phi,\psi$ are denoted by $m,\ell$, with zero used for a missing angle. On $H=1/2$, introduce time $\sigma$ through $dt=(R+S)\,d\sigma$. The new Hamiltonian $K=(R+S)(H-1/2)$ generates the same paths in $\sigma$ since $X_K=(R+S)X_H$ there. In canonical momenta $p_\mu,p_\nu$,
$$
 2K=p_\mu^2+p_\nu^2 - R-S
 +m^2(1/R+1/S)
 +\ell^2(1/(1-S)-1/(R+1)).
$$
Terms for absent angles are identically omitted, including at $S=0$ or $1$.

Choose parameters
$$
 0<u<U,\qquad
 \begin{cases}
 0<v<w<1 & (2,2),\\
 v=0,\quad 0<w<1 & (1,2),\\
 0<v<1,\quad w=1 & (2,1).
 \end{cases}
$$
In each case the free parameters range over a connected open set. Set
$$
 m=\sqrt{uvw},\qquad
 \ell=\sqrt{(1+u)(1-v)(1-w)},\qquad
 \lambda=1+u-v-w .
$$
The separated equations are
$$
 \begin{aligned}
 p_\mu^2
 &=R-\lambda-m^2/R+\ell^2/(1+R)
   =\frac{(R-u)(R+v)(R+w)}{R(R+1)},\\
 p_\nu^2
 &=S+\lambda-m^2/S-\ell^2/(1-S)
   =\frac{(u+S)(S-v)(w-S)}{S(1-S)} .
 \end{aligned}
$$
Cancel identical factors at the signed-coordinate crossings. The equalities follow by expansion. The sums give $K=0$, and each separated energy is conserved because $K$ is the sum of the two separated parts at fixed $m,\ell$. Hamilton's equations give $\mu'=p_\mu$, $\nu'=p_\nu$, with prime denoting $d/d\sigma$, and for the angles present,
$$
 \phi'=m(1/R+1/S), \qquad
 \psi'=\ell(1/(1-S)-1/(R+1)).
$$
At the wall only $p_\mu$ changes sign, by orthogonality of the coordinates. This preserves the separated equations.

Put $r=\sqrt{U-u}$ and set $R=u+z^2$ with signed $z$ increasing from $-r$ to $r$ and then resetting to $-r$ at the wall. The second oscillation uses
$$
 S=v+(w-v)\sin^2\gamma.
$$
Take $\nu=\arcsin\sqrt S$ for $(2,2)$, $\nu=\arcsin(\sqrt w\sin\gamma)$ for $(1,2)$ and $\nu=\arccos(\sqrt{1-v}\cos\gamma)$ for $(2,1)$. The period of $\gamma$ is $\pi$ in the first case and $2\pi$ in the other two, because the signed coordinate has to return too. Differentiation gives
$$
 z'=\sqrt{(u+v+z^2)(u+w+z^2)},\qquad
 \gamma'=\sqrt{u+S}.
$$
These equations give smooth continuation through each ordinary turning point. More explicitly, the signed formulas give smooth positions and momenta there, so Hamilton's equations, valid on either side, extend by continuity. The wall impacts are transverse since $U>u$. Since $dt/d\sigma\ge u$ and the time between successive impacts in $\sigma$ is a positive period, each trajectory has only finitely many impacts on any bounded time interval.

## 3. Linear motion in physical time

Let $T_R,T_S$ be the periods in $\sigma$ of the signed $z$ and $\gamma$ cycles, using respectively the full intervals $[-r,r]$ and $[0,L]$, where $L=\pi$ for $(2,2)$ and $2\pi$ otherwise. Thus
$$
 T_R=\int_{-r}^{r}\frac{dz}{\sqrt{(u+v+z^2)(u+w+z^2)}},
 \qquad
 T_S=\int_0^{L}\frac{d\gamma}{\sqrt{u+S}} .
$$
Measure each cycle by elapsed $\sigma$-time, rescaled to a $2\pi$-periodic angle. Denote time averages on the two cycles by $\langle\cdot\rangle_R,\langle\cdot\rangle_S$. Define
$$
 \begin{aligned}
 A&=2\pi/T_R,\quad B=2\pi/T_S,\quad
 D=\langle R\rangle_R+\langle S\rangle_S,\\
 C_\phi&=m\big(\langle1/R\rangle_R+\langle1/S\rangle_S\big),\\
 C_\psi&=\ell\big(\langle1/(1-S)\rangle_S-\langle1/(1+R)\rangle_R\big).
 \end{aligned}
$$
Drop absent azimuths and their frequencies throughout.

Each azimuthal speed is a sum of functions of the separate cycles. Subtracting its mean leaves a sum of continuous zero-mean functions, each of which has a periodic primitive in $\sigma$. Subtract these primitives from the azimuths to obtain a torus coordinate $\theta$ with constant velocity $\Omega=(A,B,C_\phi,C_\psi)$ in $\sigma$. This triangular change of coordinates is invertible. The physical position is continuous on this torus, including at the identification of the two ends of the radial cycle.

Similarly there is a $C^1$ periodic function $h$ of the first two angles with $\Omega\cdot\nabla h=R+S-D$. The map
$$
 G(\theta)=\theta+\Omega h(\theta)/D
 \pmod {2\pi}
$$
has Jacobian determinant $1+\Omega\cdot\nabla h/D=(R+S)/D>0$. It is a diffeomorphism. Indeed it is a local diffeomorphism of a compact connected torus, hence a covering, and its degree is one by the homotopy obtained by multiplying $h$ by a scalar in $[0,1]$. Along the flow,
$$
 \frac{dG}{dt}=\frac{\Omega}{D}=:\omega.
$$
All coordinate changes and their inverses depend continuously on the free parameters locally in their open range. For the cycle maps this follows from strict monotonicity of the elapsed-time integrals after rescaling their intervals to fixed ones. The primitives are integrals of continuous functions on fixed circles. For the inverse of $G$, compactness of the torus and uniqueness of the inverse give sequential continuity. The frequency vector $\omega$ is real analytic over the entire connected parameter domain. Indeed all its defining averages use analytic integrands on fixed compact intervals after $z=r\xi$, with radicands and denominators locally bounded away from zero for the terms present. Locally they have analytic extensions in the parameters on one common complex neighborhood, so integration preserves analyticity.

## 4. Nonconstant phases for every nonzero mode

**Lemma.** No nonzero real linear combination of the components of $\omega$ is constant on a nonempty open set of free parameters.

Suppose there were such a combination. By real analyticity it would be constant throughout the parameter domain. In case $(2,2)$ send $v,w$ to the same fixed $c\in(0,1)$ from opposite sides. In $(1,2)$ send $w$ down to $c=0$ with $v=0$. In $(2,1)$ send $v$ up to $c=1$ with $w=1$. For each fixed $0<u<U$ all integrals used above have finite limits, since only present azimuths occur. Set
$$
 J=\int_0^r\frac{dz}{u+c+z^2}
   =\frac{\alpha_c}{\sqrt{u+c}},
 \qquad
 \alpha_j=\arctan\frac r{\sqrt{u+j}}
          =\arcsin\frac r{\sqrt{U+j}} .
$$
Then $T_R\to2J$, $T_S\to L/\sqrt{u+c}$ and $D\to r/J$. For the last limit observe that the radial average of $R+c$ has integrand $(R+c)/(R+c)=1$ before normalization.

For a present $\phi$, $m\to c\sqrt u$ with $c>0$, and hence
$$
 C_\phi\ \longrightarrow
 \frac{c\sqrt u}{J}\int_0^r
       \frac{1/R+1/c}{R+c}\,dz
 =\frac{\alpha_0}{J}.
$$
For a present $\psi$, $\ell\to(1-c)\sqrt{1+u}$ with $c<1$, giving
$$
 C_\psi\ \longrightarrow
 \frac{(1-c)\sqrt{1+u}}{J}\int_0^r
       \frac{1/(1-c)-1/(1+R)}{R+c}\,dz
 =\frac{\alpha_1}{J}.
$$
Thus the limiting physical frequencies, in the stated order, are

| Blocks | Limiting vector |
| --- | --- |
| $(2,2)$ | $(\pi,2\alpha_c,\alpha_0,\alpha_1)/r$ |
| $(1,2)$ | $(\pi,\alpha_0,\alpha_1)/r$ |
| $(2,1)$ | $(\pi,\alpha_1,\alpha_0)/r$ |

Multiplication by $r$ would give
$$
 b\pi+\sum_{j\in F} b_j\arcsin\big(r/\sqrt{U+j}\big)=Cr
 \qquad (0<r<\sqrt U),
$$
where $F=\{0,c,1\}$ or $\{0,1\}$ has distinct entries. First let $r$ decrease to zero to obtain $b=0$. The coefficients of $r^{2k+1}$ for $1\le k\le |F|$ then give
$$
 \sum_{j\in F} b_j(U+j)^{-3/2} \big((U+j)^{-1}\big)^{k-1}=0 .
$$
All these coefficients of the arcsine series are nonzero before extracting the common factor. The Vandermonde matrix is invertible, so every $b_j$ vanishes. This proves the lemma.

## 5. From a common source to every late wave front

Choose a compact box $J_0$ of positive volume inside the free parameter domain with
$$
 u<\min(R_P,R_Q),\quad
 v<\min(S_P,S_Q),\quad
 w>\max(S_P,S_Q)
$$
throughout. Such a box exists since both points have $R>0$ and $0<S<1$. At each parameter $s\in J_0$, start the ray at $P$ on the outward radial branch and choose a continuous branch of the second cycle through its signed coordinate. This can be done with the formulas in Section 2 because the inequalities are strict. Set the azimuths to those of $P$. The resulting initial torus angle $\theta_0(s)$ in physical time is continuous, and the position is
$$
 X(s,\theta_0(s)+t\omega(s))
$$
for a continuous $X:J_0\times\mathbb T^n\to\overline E$ in the section, with $n=p+q$ after dimension reduction. For every $s$, the image of $X(s,\cdot)$ contains $Q$ by the same strict inequalities, the full signed cycles, and the free azimuths. We are free to average over $s$ rather than use uniform surface measure on launch directions, since only the existence of a ray hitting a given target neighborhood is at issue.

For a continuous function $F$ on $J_0\times\mathbb T^n$, with $d\theta$ normalized Haar measure, we claim
$$
 \int_{J_0} F(s,\theta_0(s)+t\omega(s))\,ds
 \ \longrightarrow\
 \int_{J_0}\int_{\mathbb T^n} F(s,\theta)\,d\theta\,ds .
$$
Uniform approximation by trigonometric polynomials in the angles with continuous parameter coefficients reduces this to a single nonzero Fourier mode $k$. Its integral has bounded continuous amplitude and phase $t\,k\cdot\omega(s)$. By the lemma the analytic phase function $k\cdot\omega$ is nonconstant. Some first partial derivative is a nonzero analytic function, so its zero set has measure zero. One elementary proof of this last fact uses induction on dimension on open boxes. Choose a slice at which the restricted function of the remaining variables is nonzero somewhere. By induction almost every line parallel to the sliced coordinate meets this slice at a nonzero value. The zeros on each such line are isolated, and Fubini applies. Analytic continuation on connected sets ensures that the function is not identically zero on any box.

On the region where that partial derivative is nonzero use the phase as one coordinate, keeping the other coordinates unchanged. Cover by countably many inverse-function neighborhoods and split into disjoint measurable pieces subordinate to them. Change of variables gives an integrable density in the phase coordinate on each piece, with the sum of the $L^1$ norms bounded by the original absolute integral. The Riemann–Lebesgue lemma gives convergence to zero for the sum. This proves the claim for real $t\to+\infty$.

Apply the claim to $F(s,\theta)=f(X(s,\theta))$ where $f$ is continuous, nonnegative, supported inside the chosen neighborhood of $Q$, and positive at $Q$. The limiting integral is strictly positive because $Q$ belongs to every projected torus and every nonempty open set of angles has positive Haar measure. Thus every sufficiently late front meets that neighborhood.

Finally, generic targets with both blocks nonzero are dense in $\overline E$. For any $\varepsilon>0$ take a finite $\varepsilon/3$-net of such targets. Each has an $\varepsilon/3$-neighborhood hit at all sufficiently late times. Taking the maximum of the finitely many time thresholds proves the theorem. $\square$

**Uniformity on compact source sets.** The convergence is uniform when $P$ ranges over any compact subset $K$ of the indicated open set. To see this, use blockwise isometries in the reduction of Section 1. Send the two source projections to the positive first axes of their respective reduced blocks, and send the target projections into the same reduced section, padded by zeros if necessary. All reduced sources lie in the compact set of pairs of lengths $(|x_P|,|y_P|)$ obtained from $K$, placed on those axes. It suffices to cover the entire reduced ellipsoid uniformly for that compact set, since the isometries preserve distances.

In the reduced ellipsoid choose a fixed finite net of generic targets. For each such target a single box $J_0$ works for every reduced source, since the positive quantities $R_P,S_P,1-S_P$ have positive minima. The same explicit choices of signs and branches give initial angles continuous in both the parameter and the reduced source. In the Fourier argument the amplitudes for each fixed mode therefore form a compact subset of $C(J_0)$ in the uniform norm. The integrals are bounded linear functionals of these amplitudes with norms at most the volume of $J_0$, uniformly in $t$. Convergence to zero is uniform on a compact subset by approximation with a finite net. The limiting positive integral for each target is independent of the source. Taking the maximum over the target net gives the claimed uniformity.

## Relation to earlier work

- S. Tabachnikov asks the generic-source question in [*Open problems in billiards and quantitative symplectic geometry*, p. 19](https://arxiv.org/pdf/2602.12896v1#page=19), 13 February 2026. Genericity in the present theorem is in the source point for each fixed ellipsoid.
- A. Ferudun, [*On Tabachnikov’s Question on the Density of Reflected Wave Fronts: Balls and Ellipses*](https://zenodo.org/records/23454031/files/AMR-129-0019-paper.pdf), unrefereed preprint dated 18 October 2026, Theorems 1.2–1.3, Proposition 2.2 and §§4.1–4.4, treats balls and planar ellipses. This proof adapts the separated time change and torus averaging in that work. The additional parameters and azimuthal frequencies require a joint check, provided here by the limiting arcsine calculation.
- D. Thomine, [*Keplerian shear in ergodic theory*](https://ahl.centre-mersenne.org/item/10.5802/ahl.42.pdf), Annales Henri Lebesgue 3 (2020), §3.3.1, Proposition 3.7, treats Liouville measure in balls and comments on ellipsoids. Theorem 3.9 concerns measures with prescribed base marginal in compact affine torus bundles. Such a formulation allows singular initial data. The argument here identifies a regular family meeting a fixed source and target, checks its physical frequencies, and obtains the needed convergence directly.
- The [October 2026 archival AIM problem 251](https://github.com/MColbrook/AIM/blob/8729eab98bafe409b66c5e39253bf56569a62327/problems/251-disk-wavefront-density.md) gives a reduction using Thomine's results for the unit disk with a noncentral point source. Its impact parameter and chord-length calculation is specific to the disk.

This is a proposed proof for independent review. No Lean verification or priority claim is made.
