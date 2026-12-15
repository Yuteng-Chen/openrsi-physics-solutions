# Eventual density of reflected wave fronts in arbitrary ellipsoids

## A partial result for Physics Commons PC-6521

Let $E$ be an ellipsoid in $\mathbb R^d$ with $d\ge2$. After a rigid motion, write
$$
 E=\left\{x=(x_1,\ldots,x_n):\ \sum_{i=1}^n\frac{|x_i|^2}{a_i}<1\right\},
 \qquad x_i\in\mathbb R^{p_i},\quad 0<a_1<\cdots<a_n.
$$
Thus the $a_i$ are the **distinct squared semiaxis lengths** and the $p_i$ their multiplicities. For $P\in E$, let $W_t(P)$ be the positions at time $t$ of unit-speed rays launched from $P$ and reflected specularly at the wall.

**Theorem.** Put $E_*=\{P\in E:\ |P_i|>0\text{ for every }i\}$. For every nonempty compact set $K\subset E_*$,
$$
 \lim_{t\to\infty}\ \sup_{P\in K}\ \sup_{Q\in\overline E}
      \operatorname{dist}(Q,W_t(P))=0.
$$
In particular, each fixed ellipsoid has an open dense, full-volume set of sources with the property in [PC-6521](https://openrsi.foundation/openrsi-physics/#commons/p/PC-006521). There are no restrictions on the eccentricities, number of distinct axis lengths, or their multiplicities. Section 6 gives a stronger conclusion for the fraction of uniformly distributed launch directions entering each fixed-radius target ball.

**Outline.** We construct a family of trajectories whose tori project onto any prescribed generic source and target. A period matrix linearizes motion in physical time. When several oscillation intervals shrink to points, the frequencies have elementary arcsine limits. If the shortest axis is simple, the first limiting test misses some frequencies. We resolve those using first and second variations, obtaining a rational identity with distinct simple poles. These computations rule out every constant nontrivial Fourier phase. Averaging over the family then gives intersection with the target neighborhood at every sufficiently late time.

The theorem addresses ellipsoids only. It leaves the general smooth strictly convex domain in PC-6521 open.

All rays from an interior point have only finitely many reflections in bounded time. Indeed, let $B$ have diagonal blocks $a_i^{-1}I$ and define
$$
 \Delta=(v^{\mathsf T}Bx)^2+(1-x^{\mathsf T}Bx)(v^{\mathsf T}Bv)
$$
for a unit velocity $v$. This quantity is strictly positive initially. Direct substitution of $x+sv$ shows that it is constant on each free segment. At the wall it reduces to $(v^{\mathsf T}Bx)^2$, which reflection preserves. Each complete chord between wall hits therefore takes time $2\sqrt\Delta/(v^{\mathsf T}Bv)\ge2a_1\sqrt\Delta>0$. In particular the wave front in the theorem is well-defined at every finite time.

## 1. Sections and confocal coordinates

For a fixed $P,Q\in E_*$ reduce each block to a subspace of dimension $\min(2,p_i)$ containing $P_i,Q_i$. The product of the subspaces is invariant under free flight and reflection, since the normal at a boundary point is proportional to $(x_i/a_i)_i$. Write $p_i$ for the reduced multiplicities from now on. Let $I=\{i:p_i=2\}$, and write $\phi_i$ for polar angles in these two-dimensional blocks. In a one-dimensional block the coordinate can have either sign.

For an interior point with all blocks nonzero define $\lambda_1,\ldots,\lambda_n$ by
$$
 \sum_i\frac{|x_i|^2}{a_i-\lambda}=1,\qquad
 a_{j-1}<\lambda_j<a_j,\qquad a_0=0.
$$
There is a unique root in each interval by monotonicity and the endpoint limits. The wall is $\lambda_1=0$. Introduce
$$
 A(t)=\prod_i(a_i-t),\quad
 A_i=\prod_{k\ne i}(a_i-a_k),\quad
 V_j=\prod_{k\ne j}(\lambda_k-\lambda_j),\quad D_j=|V_j|.
$$
The identity
$$
 1-\sum_i\frac{|x_i|^2}{a_i-t}
   =\frac{\prod_j(\lambda_j-t)}{A(t)}
$$
gives the inverse and the metric
$$
 |x_i|^2=\frac{\prod_j(a_i-\lambda_j)}{A_i},\qquad
 ds^2=\frac14\sum_j\frac{V_j}{A(\lambda_j)}\,d\lambda_j^2
       +\sum_{i\in I}|x_i|^2\,d\phi_i^2 .
$$
Indeed the block radius has logarithmic derivative $-1/(2(a_i-\lambda_j))$ in $\lambda_j$. For orthogonality subtract the two root equations and divide by the difference of their roots. The diagonal metric terms follow by differentiating the rational identity in $t$ at each root.

## 2. A family of trajectories and the signed crossings

Let
$$
 [c_1,b_1]=[0,b_1],\qquad
 a_{j-1}<c_j<b_j\quad(2\le j\le n),\qquad b_1>0,
$$
where $b_j<a_j$ is free for $j\in I$ and $b_j=a_j$ is fixed otherwise. These strict inequalities define a connected open parameter domain in the free endpoints. The intervals are disjoint and ordered. They can be chosen to contain both $\lambda_j(P)$ and $\lambda_j(Q)$ strictly in their interiors for every $j$.

Set
$$
 F(t)=(b_1-t)\prod_{j=2}^n(c_j-t)(b_j-t),\qquad
 m_i=\frac{\sqrt{-F(a_i)}}{|A_i|}\quad(i\in I).
$$
Here $F>0$ on the interiors of the intervals. At $a_i$ it is negative for $i\in I$ and zero otherwise. For absent azimuths put $m_i=0$.

On each one-dimensional cycle $j$ use a variable $s_j$ increasing along the path, given on each leg by
$$
 ds_j=\frac{|d\lambda_j|}{2\sqrt{F(\lambda_j)}}.
$$
The coordinate travels from $c_j$ to $b_j$ and back. With $e_j=1$ for $j\in I$ and $e_j=2$ otherwise, take $e_j$ such round trips as one cycle. For a one-dimensional block reverse the sign of $x_j$ whenever $\lambda_j$ reaches $b_j=a_j$. Two round trips return the sign, so both signs occur over each interior value. The wall at $c_1=0$ is always an ordinary reflection.

The physical-time flow is defined by
$$
 \dot s_j=\frac1{D_j},\qquad
 \dot\phi_i=\frac{m_i}{|x_i|^2}\quad (i\in I).
 \tag{1}
$$
Here and below a dot denotes differentiation in unit-speed physical time. We check that these are indeed billiard rays.

On a leg away from endpoints put $\dot\lambda_j=\pm 2\sqrt{F(\lambda_j)}/D_j$. In the metric of Section 1 the canonical momenta satisfy
$$
 p_j^2=\frac{F(\lambda_j)}{4A(\lambda_j)^2},
 \qquad p_{\phi_i}=m_i .
$$
Consequently the kinetic Hamiltonian satisfies
$$
 2H=\sum_j\frac{F(\lambda_j)}{A(\lambda_j)V_j}
       +\sum_{i\in I}\frac{m_i^2}{|x_i|^2}=1.
 \tag{2}
$$
For the last identity, expand $F(t)/(A(t)\prod_j(\lambda_j-t))$ in simple fractions. Its residues at $\lambda_j$ and $a_i$ are respectively the negatives of the displayed summands, using zero for canceled poles. The coefficient of $1/t$ at infinity is $-1$. This proves (2).

On every open leg each signed $p_j$ depends only on $\lambda_j$ at the fixed parameters. Differentiating the identity $H(\lambda,p(\lambda),m)=1/2$ in $\lambda_j$ gives $\dot p_j=-\partial H/\partial\lambda_j$, since $\dot\lambda_j=\partial H/\partial p_j$ by construction. The azimuthal Hamilton equations follow from (1) and constancy of $m_i$. This proves unit-speed free flight there.

At any endpoint other than the wall, $F$ has a simple zero. In the coordinate $s_j$ the distance to the endpoint is the square of a smooth signed local coordinate with nonzero derivative. This follows by substituting $\lambda_j=b_j-z^2$ or $\lambda_j=c_j+z^2$ into the defining integral. In particular at $b_j=a_j$ the signed square root giving $x_j$ is smooth after the indicated sign change. All other factors in the inverse formulas stay nonzero there by separation of the intervals. The speeds in (1) are smooth at these internal crossings and away from wall instants. Positions and velocities extend continuously there, including simultaneous crossings, so straight flight continues across them. At $\lambda_1=0$ the velocity in $\lambda_1$ reverses and all other components are unchanged. The corresponding coordinate direction is normal to the wall, as follows either from the metric or from $\partial x_i/\partial\lambda_1=-x_i/(2a_i)$ there. Thus this is specular reflection, also when another coordinate is at a signed crossing. It is transverse since $F(0)>0$. For each fixed parameter, the $D_j$ are bounded above and bounded away from zero. Hence there are only finitely many reflections and turning points on any bounded time interval.

## 3. A linear torus flow in physical time

Use the signs $\sigma_j=(-1)^{n-j}$. They give $\sigma_j D_j=\prod_{k\ne j}(\lambda_j-\lambda_k)$. For continuous functions $f$ on the union of intervals define
$$
 L_j(f)=\sigma_j e_j\int_{c_j}^{b_j}
             \frac{f(t)}{\sqrt{F(t)}}\,dt,\qquad
 M_{kj}=L_j(t^k),\quad 0\le k\le n-1.
$$
Define $Y_k=\sum_j\sigma_j\int_0^{s_j}\lambda_j(s)^k\,ds$ on the universal cover of the product of cycles. The $j$-th period of $Y$ is column $j$ of $M$. By (1) and polynomial interpolation,
$$
 \dot Y_k=\sum_j \frac{\lambda_j^k}{\prod_{l\ne j}(\lambda_j-\lambda_l)}
   =\begin{cases}0& k<n-1,\\1&k=n-1.\end{cases}
$$
These are the leading coefficients in the Lagrange interpolation formula. The matrix of first derivatives of $Y$ is a Vandermonde matrix with columns multiplied by $\sigma_j$. Its determinant has fixed nonzero sign since $\lambda_1<\cdots<\lambda_n$ everywhere, even at endpoints. By multilinearity, $\det M$ is the integral of this determinant over a product of the cycles and is nonzero as well.

The vector $w=M^{-1}Y$ therefore gives coordinates on $\mathbb R^n/\mathbb Z^n$. More explicitly, the map is a $C^1$ local diffeomorphism of tori, since each $\lambda_j(s_j)$ is continuous even at the wall seam. It is a covering by compactness. Its lift gains the $j$-th unit vector on the $j$-th cycle, so it is homotopic to the identity after rescaling the input periods to one. Its degree is one and it is a diffeomorphism. Define
$$
 \beta=M^{-1}(0,\ldots,0,1)^{\mathsf T},\qquad
 \mathcal L(f)=\sum_j\beta_j L_j(f).
$$
Thus $\dot w=\beta$ and $\mathcal L(f)$ is the coefficient of $t^{n-1}$ for every polynomial of degree at most $n-1$.

For each $i\in I$ the rational function $f_i(t)=1/(a_i-t)$ has no pole on our intervals. Put
$$
 Z_i=m_i A_i\sum_j \sigma_j\int_0^{s_j}f_i(\lambda_j(s))\,ds,
 \qquad N_{ij}=m_i A_i L_j(f_i).
$$
Partial fractions of $1/\prod_j(z-\lambda_j)$ at $z=a_i$ give $\dot Z_i=m_i/|x_i|^2=\dot\phi_i$. The corrected angle
$$
 \phi_i-Z_i+\sum_j N_{ij}w_j\pmod {2\pi}
$$
is single-valued because the periods cancel. This triangular correction is invertible. Using $2\pi w$ for the first angles, the physical angular frequency vector consists of
$$
 \omega_j=2\pi\beta_j\quad(1\le j\le n),\qquad
 \Omega_i=m_i A_i\mathcal L(f_i)\quad(i\in I).
 \tag{3}
$$

All torus maps and their inverses depend continuously on parameters locally. To see this, rescale the cycles to fixed circles. The substitutions $\lambda_1=b_1-z^2$ and $\lambda_j=(b_j+c_j)/2-((b_j-c_j)/2)\cos\theta$ for $j\ge2$ remove the integrable square-root singularities on each leg. The resulting integrals depend continuously on the parameters, and the elapsed-cycle maps have strictly increasing inverses. Compactness and uniqueness of the inverse give continuous dependence for the inverse torus map as well. The frequencies (3) are real analytic on the connected open parameter domain. After the same substitutions and rescaling $z$ to a fixed interval, the remaining radicands and denominators are locally bounded away from zero. Thus all period integrands admit analytic extensions in the parameters on a common complex neighborhood locally, and integration preserves analyticity.

## 4. Shrinking the secondary intervals

We prove that **no nontrivial real linear combination of the frequencies in (3) is constant on a nonempty open set**. Analyticity would extend any such relation to the whole parameter domain.

Write $R=b_1$, $r=\sqrt R$ and, for $j\ge2$, let $d_j=(b_j+c_j)/2$, $h_j=(b_j-c_j)/2$. Let all $h_j$ tend to zero. For $j\in I$ with $j\ge2$ take fixed centers $a_{j-1}<d_j<a_j$. For $j\notin I$ use $d_j=a_j-h_j$, with limiting center $a_j$. In formulas at the limit, $d_j$ denotes the limiting center. Define
$$
 \alpha(a)=\arcsin\sqrt{R/a}\qquad (a>R).
$$
The limiting frequencies are
$$
 \boxed{\quad
 \omega_1=\frac{\pi}{e_1r},\qquad
 \omega_j=\frac{2\alpha(d_j)}{e_jr}\quad(j\ge2),\qquad
 \Omega_i=\frac{\alpha(a_i)}r\quad(i\in I).
 \quad}
 \tag{4}
$$
We give details of the limit, which will also justify the variations used below.

For $j\ge2$ substitute $t=d_j-h_j\cos\theta$ in the period integral. The factor from its own two roots cancels the differential, leaving an integral over $[0,\pi]$. All other roots stay away. At the limit,
$$
 L_j(f)\ \longrightarrow\
 \frac{\sigma_j e_j\pi f(d_j)}
 {\sqrt{d_j-R}\prod_{k\ge2,\ k\ne j}|d_j-d_k|}.
$$
For $j=1$ the limiting denominator of the integrand is $\sqrt{R-t}\prod_{k\ge2}(d_k-t)$. The limiting moment matrix stays invertible by the same signed Vandermonde integral, now with point masses for the collapsed intervals. The same applies to partial collapses. Near these limits all the period integrals under consideration are analytic and even in each $h_j$ if its center is held fixed. Indeed the other columns depend on $h_j^2$, and the column for $j$ is unchanged by $\theta\mapsto\pi-\theta$ and $h_j\mapsto-h_j$. The same is true of the azimuthal factors $m_i$ for $i\in I$. No point $a_i$ with an azimuth collides with a limiting interval. The auxiliary analytic extension with a fixed center for a singleton is used only to compute a derivative along the admissible path $d_j=a_j-h_j$.

Let $g(t)=\prod_{j\ge2}(t-d_j)$. The identity $\mathcal L(g)=1$ at the limit gives $2r e_1\beta_1=1$. Then $\mathcal L(g/(t-d_j))=0$ for $j\ge2$ gives
$$
 \frac{e_j\beta_j\pi}{\sqrt{d_j-R}}
   =e_1\beta_1\int_0^R\frac{dt}{(d_j-t)\sqrt{R-t}}
   =\frac{2e_1\beta_1\alpha(d_j)}{\sqrt{d_j-R}}.
$$
Finally $(g(t)-g(a_i))/(a_i-t)$ has degree at most $n-2$ or vanishes. Thus
$$
 \mathcal L(f_i)=\frac{\mathcal L(gf_i)}{g(a_i)},\qquad
 \frac{m_i A_i}{g(a_i)}=\sqrt{a_i-R}
$$
at the limit, where the second sign follows from the ordering of the centers. Only the first interval contributes to $\mathcal L(gf_i)$. The preceding integral with $a_i$ in place of $d_j$ proves the azimuthal part of (4). For $n=1$ these computations hold with empty products and no secondary intervals.

### 4.1. A shortest axis of multiplicity at least two

Here $R$ varies over $(0,a_1)$. The numbers $d_j$ for $j\ge2$ and $a_i$ for $i\in I$ are all distinct. If there were a constant combination, (4) multiplied by $r$ would give
$$
 B+\sum_{a\in\mathcal A}B_a\arcsin(r/\sqrt a)=Cr
 \qquad (0<r<\sqrt{a_1}),
$$
where $\mathcal A$ is the set of these distinct numbers. Let $r\downarrow0$ to get $B=0$. The coefficients of $r^{2k+1}$ for $1\le k\le|\mathcal A|$ then give
$$
 \sum_{a\in\mathcal A} B_a a^{-3/2}(1/a)^{k-1}=0 .
$$
The arcsine series has nonzero coefficients at these orders, and the Vandermonde matrix in $1/a$ is invertible. All coefficients vanish. This settles the case, including balls.

### 4.2. A simple shortest axis

Now $R=a_1$ is fixed, $e_1=2$ and $n\ge2$. In a proposed constant combination, the coefficient of $\omega_j$ for each $j\ge2$ in $I$ vanishes by varying its limiting center in (4). If $j\ge2$ is a singleton, let the other intervals collapse and differentiate along $d_j=a_j-h_j$ at $h_j=0$. By the evenness at fixed center proved above, the only first derivative is from moving the center in (4). Only $\omega_j$ there varies, with nonzero derivative. Thus its coefficient also vanishes. A candidate relation now has the form
$$
 B\omega_1+\sum_{i\in I}B_i\Omega_i=C .
 \tag{5}
$$

Fix one index $j\ge2$ and collapse every secondary interval except $j$. Write $d_j=R+c$, $h_j=h$, with $c>h>0$. The two active intervals are $[0,R]$ and $[R+c-h,R+c+h]$. Put
$$
 \rho(z)=\big((z^2+c)^2-h^2\big)^{-1/2},\quad
 J=\int_0^r\rho(z)\,dz,\quad K_0=\int_0^r z^2\rho(z)\,dz,
$$
$$
 S=c-h\cos\theta,\quad H=\int_0^\pi S^{-1/2}\,d\theta,\quad
 M_0=\int_0^\pi S^{1/2}\,d\theta,\quad
 L=K_0+JM_0/H .
$$
The symbol $K_0$ here denotes an integral, unrelated to the compact source set $K$. Multiplying test polynomials by $g_0(t)=\prod_{k\ge2,\,k\ne j}(t-d_k)$ removes the collapsed columns. The first active column then has negative sign and the second has positive sign. With $t=R-z^2$ and $t=R+S$ respectively, the identities $\mathcal L(g_0)=0$, $\mathcal L((t-R)g_0)=1$ become
$$
 -2e_1\beta_1J+e_j\beta_jH=0,\qquad
 2e_1\beta_1K_0+e_j\beta_jM_0=1 .
$$
Consequently $\omega_1=\pi/(e_1 L)$.

For each $i\in I$ put $u=a_i-R>0$ and
$$
 N_u=\int_0^r\frac{\rho(z)}{u+z^2}\,dz,\qquad
 B_u=\frac1H\int_0^\pi\frac{S^{-1/2}}{u-S}\,d\theta,\qquad
 \eta_u=\operatorname{sgn}(u-c)\sqrt{(u-c)^2-h^2}.
$$
The point $u$ lies outside $[c-h,c+h]$. As before $\mathcal L(g_0 f_i)=g_0(a_i)\mathcal L(f_i)$, and now $m_i A_i/g_0(a_i)=\sqrt u\,\eta_u$. Substitution of the preceding two-column equations gives
$$
 \Omega_i=\frac{V_u}{L},\qquad V_u=\sqrt u\,\eta_u(JB_u-N_u).
$$

The following expansions at fixed center resolve (5):
$$
 \begin{aligned}
 L &= r+h^2 L_2+O(h^4),\qquad
 L_2=\frac{r}{4c(R+c)},\\
 V_u&=\alpha(R+u)+h^2\frac{\sqrt u\,L_2}{u-c}+O(h^4).
 \end{aligned}
 \tag{6}
$$
To verify them put $D=u-c$ and write
$$
 J_k=\int_0^r\frac{dz}{(z^2+c)^k},\qquad
 N_k^*=\int_0^r\frac{dz}{(u+z^2)(z^2+c)^k}.
$$
Averaging Taylor series in $\theta$, with mean square of $\cos\theta$ equal to $1/2$, gives
$$
 M_0/H=c-h^2/(4c)+O(h^4),\quad
 B_u=\frac1D+h^2\left(\frac1{2D^3}-\frac1{4cD^2}\right)+O(h^4).
$$
Hence $\eta_u B_u=1-h^2/(4cD)+O(h^4)$, including negative $D$. Also $\rho=(z^2+c)^{-1}+\frac12h^2(z^2+c)^{-3}+O(h^4)$ uniformly on $[0,r]$. Thus the quadratic coefficient of $L$ is $J_2/2-J_1/(4c)=L_2$ by integrating the derivative of $z/(z^2+c)$. The coefficient of $V_u/\sqrt u$ is
$$
 \frac{J_3-DN_3^*}{2}-\frac{J_1}{4cD}+\frac{N_1^*}{2D}
 =\frac{J_2}{2D}-\frac{J_1}{4cD}=\frac{L_2}{D}
$$
since $J_3-DN_3^*=N_2^*$ and $J_2-DN_2^*=N_1^*$. The constant terms follow from (4). This proves (6).

If $I$ is nonempty, choose $j\in I$ and vary its center over the open gap. Multiply (5) by $L$ and compare the quadratic terms using $L_2>0$. This yields
$$
 \sum_{i\in I}\frac{B_i\sqrt{a_i-R}}{a_i-R-c}=C
$$
throughout a nonempty open interval of $c$. After clearing denominators this is a polynomial identity. Evaluating at the distinct $a_i-R$ proves $B_i=0$ for every $i$, and then $C=B=0$.

If $I$ is empty, choose any $j\ge2$. Write $c_0=a_j-R>0$. The integrals defining $L$ are analytic near $(c_0,0)$ and even in $h$ at fixed $c$. Since $L(c,0)=r$, we have $\partial_c^m L(c,0)=0$ for $m\ge1$, and evenness gives $\partial_c\partial_h L(c,0)=0$. Thus along the required path $c=c_0-h$,
$$
 \left.\frac12\frac{d^2}{dh^2}L(c_0-h,h)\right|_{h=0}
 =\tfrac12(\partial_h^2-2\partial_c\partial_h+\partial_c^2)L(c_0,0)
 =\frac{r}{4(a_j-R)a_j}>0 .
$$
Thus $\omega_1$ varies and (5) is trivial. This completes the proof of the frequency assertion.

## 5. Hitting every neighborhood at all sufficiently late times

First work in a fixed reduced ellipsoid. Given $P,Q\in E_*$ choose a compact box $J_0$ of positive volume in the free endpoint parameters such that
$$
 c_j<\min(\lambda_j(P),\lambda_j(Q)),\qquad
 b_j>\max(\lambda_j(P),\lambda_j(Q))
$$
for all $j$ throughout the box. The strict inequalities in Section 1 guarantee this choice. For each parameter $s$ choose the initial legs and signed sheets through $P$ continuously, using for instance the increasing legs with the required signs in scalar blocks. Set the azimuths to those of $P$. By Section 3 we obtain a continuous initial angle $\Theta_0(s)$ and a continuous position map $X(s,\Theta)$ on the common torus of dimension $m=n+|I|$, with all angle periods $2\pi$. The position at time $t$ is
$$
 X(s,\Theta_0(s)+t\,\varpi(s)),\qquad
 \varpi=(\omega_1,\ldots,\omega_n,(\Omega_i)_{i\in I}).
$$
The image of every torus under $X(s,\cdot)$ contains $Q$. This follows from the same endpoint inequalities, the independent signed sheets and the free azimuths. These are actual rays from $P$ by Section 2. No statement about uniform measure on the sphere of launch directions is needed.

For each continuous $G$ on $J_0\times\mathbb T^m$, with normalized Haar measure $d\Theta$, we have
$$
 \int_{J_0}G(s,\Theta_0(s)+t\varpi(s))\,ds
 \ \longrightarrow\
 \int_{J_0}\int_{\mathbb T^m}G(s,\Theta)\,d\Theta\,ds.
 \tag{7}
$$
Indeed uniform approximation by finite trigonometric sums with continuous parameter coefficients reduces this to a nonzero mode $k\in\mathbb Z^m$. Its amplitude is continuous and its phase function $k\cdot\varpi$ is nonconstant real analytic by Section 4. Some partial derivative of this phase is therefore analytic and nonzero almost everywhere. For completeness, a nontrivial analytic function on a connected open set has a null zero set. On each open box one can choose a coordinate slice on which it is nonzero somewhere, by analytic continuation. By induction on dimension almost every line perpendicular to that slice meets it at a nonzero value. The zeros on such a line are isolated, and Fubini proves the claim.

Where that derivative is nonzero use the phase as a coordinate, leaving the others unchanged. Cover by countably many inverse-function neighborhoods and partition into disjoint measurable pieces subordinate to them. Change of variables on each piece and integration in the other coordinates give an $L^1$ density in the phase coordinate. The sum of their $L^1$ norms is bounded by the integral of the original absolute amplitude. Thus the Riemann–Lebesgue lemma applies to the summed density and proves (7) as real $t\to+\infty$.

Apply (7) to $G(s,\Theta)=f(X(s,\Theta))$, with $f$ continuous and nonnegative, supported in the chosen neighborhood of $Q$ and positive at $Q$. The limit is strictly positive since each projected torus contains $Q$ and nonempty open sets of angles have positive Haar measure. The neighborhood is hit at every sufficiently late time.

To obtain uniformity in $P$ and return to the full ellipsoid, send each source projection to the positive first axis of its block and each target projection into the same fixed reduced section by blockwise isometries. The reduced sources corresponding to $K$ form a compact set in that section, represented by the block lengths. We can therefore use a finite $\varepsilon/3$-net of generic targets for the entire closed reduced ellipsoid, independent of the source. For each such target a common box $J_0$ works for all reduced sources by compactness and the strict coordinate bounds. The initial angles vary jointly continuously with source and parameter by the same choice of legs and signs.

The convergence in (7) for the fixed test function of each target is uniform in these sources. For each nonzero mode the amplitudes form a compact subset of $C(J_0)$ in the uniform norm. The integrals against the oscillatory factors are bounded linear functionals of norm at most the volume of $J_0$, so convergence to zero is uniform on this compact set by approximation with a finite net. The limiting integral is independent of the source. Taking the maximum of the finitely many thresholds for $\varepsilon/3$-neighborhoods proves the theorem, since the section is invariant and the isometries preserve distances. $\square$

## 6. A positive fraction of the launch directions

**Corollary.** Let $\sigma$ denote normalized surface measure on the full unit sphere of directions. For $K$ as in the theorem and any $\varepsilon>0$ there are $\eta>0$ and $T<\infty$ such that for all $P\in K$, $Q\in\overline E$ and $t\ge T$,
$$
 \sigma\{v:\ |X_t(P,v)-Q|<\varepsilon\}\ge\eta .
$$
Here $X_t(P,v)$ is the ray position after finitely many reflections. The bound concerns each late time separately.

**Proof.** Restore the original multiplicities $p_i$ and write $I=\{i:p_i\ge2\}$. By blockwise orthogonal transformations we can place each $P_i$ on the positive first axis, with unit vector $b_i^0$. The resulting set of sources is compact. These transformations preserve both surface measure on directions and the ellipsoid. For $i\in I$ choose a unit vector $u_i$ perpendicular to $b_i^0$ in its block. The pair $(b_i^0,u_i)$ defines the reduced plane for that block. Allow $u_i$ to range over its sphere $S^{p_i-2}$, with counting measure in dimension zero. Use the product of these measures, denoted by $d\nu(u)$, and interpret an empty product as one point of mass one.

Fix a generic target $Q$. Choose $u^0$ so that these planes contain its block projections, and a common parameter box $J_0$ as in Section 5. At each parameter $s$ start on the increasing legs through $P$ with the scalar signs positive. The azimuths start at zero. The velocity $v=v_P(s,u)$ is a smooth function with transverse component $(m_i/|P_i|)u_i$ in block $i\in I$. This follows directly from (1) and the derivative of the inverse coordinate formula. The number of variables is
$$
 (n-1)+|I|+\sum_{i\in I}(p_i-2)=d-1 .
$$

The map $(s,u)\mapsto v_P(s,u)$ is injective with nonsingular differential. In fact, given $P,v$ in its image, the derivatives $\dot\lambda_j$ at $P$ are determined smoothly by differentiating the confocal equations. We recover
$$
 F(\lambda_j(P))=D_j^2\dot\lambda_j^2/4,\qquad
 F(a_i)=-A_i^2\big(|P_i|^2|v_i|^2-\langle P_i,v_i\rangle^2\big).
$$
The last expression also gives zero for a scalar block. The $2n$ evaluation points are distinct. Interpolation gives a unique polynomial of degree at most $2n-1$. On the image it coincides with the product in Section 2, whose coefficient of $t^{2n-1}$ is $-1$ for unit speed. More generally, scaling $v$ scales both sets of interpolation values quadratically, so the leading coefficient is $-|v|^2$. The ordered simple roots recover the free endpoints. Each $u_i$ is the direction of the nonzero component perpendicular to $P_i$. These inverse formulas are smooth near image points, by smooth dependence of simple roots. They give a local left inverse. Equal dimensions now imply nonsingularity. The surface Jacobian is continuous in these variables and in the normalized source, so it has a positive lower bound on their compact product. This bound includes the constant normalizing surface measure.

Take a compact neighborhood $U_0$ of $u^0$ with positive $\nu$-measure small enough that transporting $Q$ from the planes for $u^0$ to those for any $u\in U_0$ moves it by less than $\varepsilon/6$. For $p_i=2$ take the singleton $\{u_i^0\}$ in $S^0$, an open neighborhood of counting measure one. Let $f$ be continuous, between zero and one, equal to one on the closed $\varepsilon/6$-ball about $Q$ and supported in the $\varepsilon/3$-ball. Write $X(s,\Theta,u)$ for the embedded position on each reduced torus. The initial reduced angle is independent of $u$, and every projected torus contains the transported target. Apply (7) to
$$
 G(s,\Theta)=\int_{U_0} f(X(s,\Theta,u))\,d\nu(u).
$$
Let $c_*>0$ be the uniform lower bound for the surface Jacobian. Restricting to the injective image of $J_0\times U_0$, bounding the indicator below by $f$ there and changing variables gives
$$
 \sigma\{v:\ |X_t(P,v)-Q|<\varepsilon/3\}
 \ \ge\ c_* \int_{J_0}G(s,\Theta_0(s)+t\varpi(s))\,ds .
$$
For each $s$ and $u\in U_0$ the torus contains the transported target where $f=1$, so the integral of $f$ over its angles is positive by continuity. The right side therefore tends to a strictly positive limit independent of the normalized source. By the uniform convergence in Section 5 it is at least half this limit for every sufficiently late time, uniformly in the source. A finite $\varepsilon/3$-net of generic targets in the full closed ellipsoid now suffices. Take the minimum of the resulting positive bounds and the maximum of the time thresholds. $\square$

## Context and scope

- S. Tabachnikov asks the generic-source question in [*Open problems in billiards and quantitative symplectic geometry*, p. 19](https://arxiv.org/pdf/2602.12896v1#page=19), 13 February 2026.
- A. Ferudun, [*On Tabachnikov’s Question on the Density of Reflected Wave Fronts: Balls and Ellipses*](https://zenodo.org/records/23454031/files/AMR-129-0019-paper.pdf), unrefereed preprint dated 18 October 2026, Theorems 1.2–1.3, Proposition 2.2 and §§4.1–4.4, treats balls and planar ellipses. The averaging argument here follows the same strategy with more parameters. The higher-dimensional physical frequencies are computed directly from period integrals.
- D. Thomine, [*Keplerian shear in ergodic theory*](https://ahl.centre-mersenne.org/item/10.5802/ahl.42.pdf), Annales Henri Lebesgue 3 (2020), Proposition 3.7 and the following remark discuss Liouville measure in balls and ellipsoids. Theorem 3.9 treats initial measures with prescribed base marginal on compact affine torus bundles. The [October 2026 archival AIM problem 251](https://github.com/MColbrook/AIM/blob/8729eab98bafe409b66c5e39253bf56569a62327/problems/251-disk-wavefront-density.md) uses this framework in the disk. The proof here constructs a common regular parameter family through a fixed source and target and verifies the physical frequencies needed for (7).
- Separation for ellipsoidal billiards is classical. For background see P. H. Richter, A. Wittek, M. P. Kharlamov and A. P. Kharlamov, [*Action Integrals for Ellipsoidal Billiards*](https://www.itp.uni-bremen.de/prichter/download/EllipsoidActions.pdf), Z. Naturforsch. A 50 (1995), 693–710, especially equations (69)–(76) and Figure 9 for the oblate case. Sections 1–3 derive the particular coordinate and time conventions used above.
- P. S. Casas and R. Ramírez-Ros, [*The frequency map for billiards inside ellipsoids*, Appendix A.7, equation (A.10)](https://arxiv.org/pdf/1004.5499#page=44), give the arcsine limit for simultaneous regular collapse of the billiard-map rotation numbers. V. Dragović and M. Radnović, [*Periodic ellipsoidal billiard trajectories and extremal polynomials*, Theorem 5.4](https://arxiv.org/pdf/1804.02515#page=19), address injectivity of the frequency map on components of nondegenerate caustic parameters. The present argument needs absolute frequencies per unit time and includes extra angular coordinates for repeated axes. In particular, when $a_1$ is simple the first limit (4) alone leaves the relation (5) undecided.

The result is offered for independent review. No formal verification or general priority claim is made.
