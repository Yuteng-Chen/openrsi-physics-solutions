# All point sources in ellipsoids with two semiaxis lengths

This supplement uses the coordinates, time change and Fourier argument of the [main proof](proof.md). The result there for the open dense set of sources is independent of this supplement.

**Theorem.** Consider the ellipsoid
$$
 E=\{(x,y)\in\mathbb R^p\times\mathbb R^q:\ |x|^2/a^2+|y|^2/b^2<1\},
 \qquad 0<a<b,\quad p,q\ge1,\quad p+q\ge3.
$$
The unit-speed specular front from $P\in E$ satisfies
$$
 \lim_{t\to\infty}\ \sup_{Q\in\overline E}
      \operatorname{dist}(Q,W_t(P))=0
$$
for **all** interior sources if $q\ge2$. If $q=1$, precisely the two points $(0,\pm\sqrt{b^2-a^2})$ fail.

## 1. Reductions for sources on the axes

As in the main proof, scale the squared semiaxes to $U,U+1$, and write $r=\sqrt U$. It suffices to hit every neighborhood of each interior target $Q$ with both blocks nonzero at all sufficiently late times. The finite-net argument in the main proof then applies. For a given source and target we can reduce either block to the span of their projections, or a larger subspace if desired. A zero projection of the source thus allows reduction of that block to dimension one.

For brevity we recall the part of the argument that will be reused. A continuously parametrized family of tori carrying linear flow in physical time suffices, provided that

1. the initial angles through $P$ can be chosen continuously on a parameter box of positive volume,
2. the projection of each torus contains $Q$, and
3. its frequencies are real analytic on a connected open parameter set containing the box, with no nonzero Fourier combination constant on an open set.

Section 5 of the main proof then gives the required eventual intersection. The proof even works when a selected coordinate of $P$ lies at a signed crossing, as the chosen starting angle can then be fixed at the crossing. The relevant parameters below can always be restricted to a small compact box inside the strict inequalities stated for them.

Sources with both blocks nonzero were treated in the main proof. Two further cases use the very same tori and frequency calculations.

- If $y_P=0$ and $x_P\ne0$ and $p\ge2$, reduce to $(2,1)$. Now $R_P=|x_P|^2$ and $S_P=1$. Choose $0<u<\min(R_P,R_Q)$, $0<v<S_Q$ and $w=1$. The signed long coordinate vanishes at $\gamma=\pi/2$, which is a regular crossing.
- If $x_P=0$, $|y_P|>1$ and $q\ge2$, reduce to $(1,2)$. Now $R_P=|y_P|^2-1$ and $S_P=0$. Choose $0<u<\min(R_P,R_Q)$, $v=0$ and $S_Q<w<1$. Start at $\gamma=0$.

When the needed section in these cases is planar, use Section 3 below. The center also reduces to a planar ellipse for every target. For $x_P=0$ and $0<|y_P|<1$ use Section 2 if $q\ge2$ and Section 3 if $q=1$. The remaining focal sphere $x_P=0$, $|y_P|=1$ is treated in Section 4.

## 2. The interior of the focal disk

Here $x_P=0$, $0<|y_P|<1$ and $q\ge2$. Work in a $(1,2)$ section, now allowing the short coordinate to change sign through $\mu=0$ instead of through $\nu=0$. Put
$$
 z=\sinh\mu,\qquad R=z^2,\qquad
 S=v+(w-v)\sin^2\gamma,\qquad 0<v<w<1.
$$
Thus $x=z\sqrt S$, $y=\sqrt{1+z^2}\sqrt{1-S}\,e_\psi$. Use $u=0$, $m=0$, $\ell=\sqrt{(1-v)(1-w)}$ in the separated equations of the main proof. They hold through $z=0$ after cancelling the factor $R$ in the numerator and denominator of $p_\mu^2$. In particular $R+S\ge v$ and the coordinate chart is regular through that crossing. The motion is
$$
 |z'|=\sqrt{(z^2+v)(z^2+w)},\qquad
 \gamma'=\sqrt S,\qquad
 \psi'=\ell\big((1-S)^{-1}-(1+z^2)^{-1}\big),\qquad
 t'=z^2+S,
$$
where a prime denotes differentiation in the separated time $\sigma$. The signed coordinate $z$ travels from $-r$ to $r$ and back, reversing at the two walls, with transverse impacts. The period of $\gamma$ is $\pi$. The first cycle includes both signs of $x$. Choose
$$
 0<v<\min(S_P,S_Q),\qquad \max(S_P,S_Q)<w<1,
 \quad S_P=1-|y_P|^2.
$$
Start at $z=0$ moving toward $r$ and choose the increasing branch of $S$ at $S_P$. These choices give a continuous initial angle. Each torus contains the target in its projection, and all the constructions in Section 3 of the main proof apply, with the radial cycle now going in both directions.

### Frequencies for this signed cycle

Define
$$
 \rho(z)=\frac{1}{\sqrt{(z^2+v)(z^2+w)}},\qquad
 J=\int_0^r\rho\,dz,\quad K=\int_0^r z^2\rho\,dz,\quad
 N=\int_0^r\frac{\rho}{1+z^2}\,dz,
$$
$$
 H=\int_0^\pi S^{-1/2}\,d\gamma,\qquad
 M=\int_0^\pi S^{1/2}\,d\gamma,\qquad
 B=\frac1H\int_0^\pi\frac{S^{-1/2}}{1-S}\,d\gamma .
$$
The two periods in $\sigma$ are $4J,H$, and the average of $t'$ is $K/J+M/H$. Hence the physical angular frequencies of the radial, polar and azimuthal cycles are
$$
 \omega=\frac{1}{L}\left(\frac{\pi}{2},\frac{2\pi J}{H},V\right),
 \qquad L=K+J M/H,\qquad V=\ell(JB-N).
$$
These are analytic throughout $0<v<w<1$.

### A second-order test for constant combinations

Approach the diagonal by $v=c-h$, $w=c+h$ for any fixed $0<c<1$ and $h\downarrow0$. Write $d=1-c$ and
$$
 J_i=\int_0^r\frac{dz}{(z^2+c)^i},\qquad
 N_i=\int_0^r\frac{dz}{(1+z^2)(z^2+c)^i},\qquad
 \alpha_j=\arctan(r/\sqrt j)\quad(j>0).
$$
At $h=0$ we have $L=r$, $2\pi J/H=2\alpha_c$, and $V=\alpha_1$. In fact $J_1-dN_1=\int_0^r (1+z^2)^{-1}dz$. Thus the coefficient of the polar frequency in any constant linear combination must vanish, since $\alpha_c$ varies with $c$.

The other two frequencies require one more term. We have
$$
 \begin{aligned}
 L &= r+h^2 L_2+O(h^4),\qquad
 L_2=\frac{r}{4c(U+c)},\\
 V &= \alpha_1+h^2 L_2/d+O(h^4).
 \end{aligned}
$$
Here are the expansions in detail. The integrands are analytic for small $h$ and the integrals are even in $h$. Since $S=c-h\cos(2\gamma)$ and the mean square of $\cos(2\gamma)$ is $1/2$, Taylor expansion gives
$$
 \frac MH=c-\frac{h^2}{4c}+O(h^4),\quad
 B=\frac1d+h^2\left(\frac1{2d^3}-\frac1{4cd^2}\right)+O(h^4),
 \quad \ell B=1-\frac{h^2}{4cd}+O(h^4).
$$
Also $\rho=(z^2+c)^{-1}+\frac12 h^2(z^2+c)^{-3}+O(h^4)$ uniformly on $[0,r]$. Thus the coefficient in $L$ is $J_2/2-J_1/(4c)=L_2$ by integrating the derivative of $z/(z^2+c)$. Using $\ell=d-h^2/(2d)+O(h^4)$, the coefficient in $V$ is
$$
 \frac{J_3-dN_3}{2}-\frac{J_1}{4cd}+\frac{N_1}{2d}
 =\frac{J_2}{2d}-\frac{J_1}{4cd}=\frac{L_2}{d},
$$
because $J_3-dN_3=N_2$ and $J_2-dN_2=N_1$.

By analyticity a constant combination on an open set would hold for all parameters. After eliminating the polar term it would give $a\pi/2+bV=CL$. The quadratic coefficients give $b/(1-c)=C$ for every $c$ since $L_2>0$. Hence $b=C=0$ and then $a=0$. This proves the frequency condition and completes this case.

## 3. The planar sections

The needed planar statement follows from [Ferudun, Theorem 1.3](https://zenodo.org/records/23454031/files/AMR-129-0019-paper.pdf). To keep this argument independent of the status of that preprint, we give the frequency checks here. They use the same two separated regimes as in §§4.1–4.4 there.

For a planar ellipse the short and long coordinates are both signed. The target still has $R_Q>0$ and $0<S_Q<1$.

**Outside the focal segment.** This includes $x_P\ne0$, and also $x_P=0$, $|y_P|>1$. Use $R=u+z^2$, $0<u<\min(R_P,R_Q)$, $v=0$, $w=1$, $\nu=\gamma$ on a full $2\pi$ cycle. Now both azimuths are absent. The positive $\mu$ branch and all signs of $\sin\nu,\cos\nu$ cover source and target. As in the main proof the radial coordinate resets at the wall, with $|z|\le r_u=\sqrt{U-u}$.

Write
$$
 J=\int_0^{r_u}\frac{dz}{\sqrt{(u+z^2)(1+u+z^2)}},\qquad
 K=\int_0^{r_u}\sqrt{\frac{u+z^2}{1+u+z^2}}\,dz,
$$
$$
 H=\int_0^{\pi/2}\frac{d\gamma}{\sqrt{u+\sin^2\gamma}},\qquad
 M=\int_0^{\pi/2}\sqrt{u+\sin^2\gamma}\,d\gamma .
$$
The periods are $2J,4H$ and the mean of $t'$ is $D=K/J+M/H-u$. The physical frequencies are $(\pi/J,\pi/(2H))/D$. As $u\uparrow U$ the first diverges and the second tends to $\pi/(2M(U))$. As $u\downarrow0$, $H/J\to1$ since replacing the upper endpoint $r_u$ of $J$ by infinity gives $H$ after $z=\sqrt u\tan\gamma$, the omitted tail stays bounded and $H\to\infty$. By dominated convergence $K\to\sqrt{U+1}-1$ and $M\to1$. Also $uH\to0$ by $H\le\pi/(2\sqrt u)$. Thus the second frequency tends to $\pi/(2\sqrt{U+1})$. The two limits differ because $\sqrt{U+\sin^2\gamma}>\sqrt{U+1}\sin\gamma$ for $0\le\gamma<\pi/2$. Analyticity on $0<u<U$ proves the frequency condition.

**Inside the focal segment.** For $x_P=0$, $|y_P|<1$, use the signed radial cycle in Section 2, now with $w=1$, $\ell=0$, $\cos\nu=\sqrt{1-v}\cos\gamma$, and $\gamma$ of period $2\pi$. Choose $0<v<\min(1-|y_P|^2,S_Q)$. Both signs of both coordinates are available. In particular for the center take $z=0$ and $\gamma=\pi/2$.

Use $J,K$ of Section 2 at $w=1$ and now define
$$
 H=\int_0^{\pi/2}\frac{d\gamma}{\sqrt{v+(1-v)\sin^2\gamma}},
 \qquad M=\int_0^{\pi/2}\sqrt{v+(1-v)\sin^2\gamma}\,d\gamma .
$$
Here the periods are $4J,4H$. The frequencies are $(\pi/(2J),\pi/(2H))/(K/J+M/H)$. Any constant combination would give
$$
 aH+bJ=C(KH+MJ)
$$
on $0<v<1$. As above $H-J=\int_r^\infty[(z^2+v)(z^2+1)]^{-1/2}\,dz$ tends to a finite positive number as $v\downarrow0$. We have $H\to\infty$, $K\to\sqrt{U+1}-1$ and $M\to1$. Moreover $(K+M-\sqrt{U+1})H\to0$. To see the last estimate, $H=O(1+|\log v|)$ by comparison near $0$ with $(v+\mathrm{const}\,\gamma^2)^{-1/2}$. The change of $M$ from its value at zero is bounded by $(\pi/2)\sqrt v$. The change of $K$ is at most $r\sqrt v$, using $0\le z-z^2/\sqrt{z^2+v}\le\sqrt v$.

First divide the proposed identity by $H$ and let $v\downarrow0$ to obtain $a+b=C\sqrt{U+1}$. Then substitute $J=H-(H-J)$ and take the limit again using the preceding estimate. This gives $b=C$. At $v=1$ the continuous limits are $J=\arctan r$, $K=r-\arctan r$ and $H=M=\pi/2$. If $C\ne0$, the identity would now require
$$
 \sqrt{U+1}-r=1-\frac{2}{\pi}\arctan r.
$$
Putting $\alpha=\arctan r\in(0,\pi/2)$, the left side is $\tan(\pi/4-\alpha/2)$. This strictly convex function lies strictly below the chord joining its endpoint values $1,0$, which is the right side. Thus $C=a=b=0$. This proves the frequency condition for the second planar regime.

In both regimes smoothness at signed crossings follows from the explicit trigonometric formulas, and transverse reflections and the continuity of the torus projections follow exactly as in Sections 2–3 of the main proof.

## 4. The focal sphere

Suppose $P=(0,e)$ with $|e|=1$. First assume $q\ge2$. Choose an oriented two-dimensional long-coordinate plane containing $e$ and $y_Q$, and use a short-coordinate line containing $x_Q$. Write $e_\theta$ for the unit vector at angle $\theta$ in the long plane with $e_0=e$, and $e_\theta^\perp$ for its positive quarter turn. In this section put $B=U+1$.

### Exact return after one reflection

From $(0,e_\theta)$ use a unit velocity
$$
 V=(X,Ae_\theta+\ell e_\theta^\perp),\qquad |X|^2+A^2+\ell^2=1.
$$
For $0\le\ell\le1$ set $D=\sqrt{B-\ell^2}$ and $\delta=2\arccos(\ell/\sqrt B)$. After exactly one reflection, at time $T=2D$ the ray is at $(0,e_{\theta+\delta})$, independently of $A,X$. Its long-coordinate angular momentum is still $\ell$.

Indeed let $V_y=Ae_\theta+\ell e_\theta^\perp$. The positive root of the wall equation
$$
 (U+|X|^2)s^2+2UA s-U^2=0
$$
is $s=U/(D+A)$. We have $0<s\le D-A<2D$ since $D^2-A^2=U+|X|^2$. At the wall an outward normal is
$$
 n=(sX/U,(e_\theta+sV_y)/B).
$$
Then $V\cdot n=D/B$ and
$$
 |n|^2=\frac1B\left(1+\frac{|X|^2}{(D+A)^2}\right).
$$
Write $V'=V-\lambda n$ for the reflected velocity with $\lambda=2(V\cdot n)/|n|^2$. These formulas give $(2D-s)\lambda=2D(D+A)$. Evaluating $(0,e_\theta)+2DV-(2D-s)\lambda n$ now gives short coordinate zero and long coordinate
$$
 (1-2D^2/B)e_\theta+(2D\ell/B)e_\theta^\perp=e_{\theta+\delta}.
$$
The final point is interior, so the segment from the wall to that point has no other reflection by convexity. Angular momentum in the long plane is preserved in free flight and by reflection, since the long part of the normal is radial.

For every fixed $\ell$ the map of allowed velocities onto the velocities with the same momentum at the new point is surjective. Reverse any desired final velocity. The calculation with $-\ell$ gives rotation by $-\delta$ modulo $2\pi$ in the same time and returns to the original point. Reversing this trajectory proves surjectivity. Thus after $k$ such returns, at time $kT$, every allowed velocity with momentum $\ell$ is available at $(0,e_{k\delta})$.

### Phase averaging of the return times

Rotate the long plane so that its starting vector is $e_0=e$ as above. To aim toward $Q$ at momentum zero choose a reference angle $\beta$ with $e_\beta=y_Q/|y_Q|$. Let $\tau_0$ be the distance from $(0,e_\beta)$ to $Q$. The straight unit velocity toward $Q$ then has the form $(X_0,A_0e_\beta)$, with zero long angular momentum. It reaches $Q$ before the first wall and $0<\tau_0<T(0)$.

At angle $\theta$ use the allowed velocity
$$
 \big(\sqrt{1-\ell^2}X_0,\ 
       \sqrt{1-\ell^2}A_0e_\theta+\ell e_\theta^\perp\big).
$$
For $\ell$ sufficiently small, $\theta$ close to $\beta$ and $\tau$ close to $\tau_0$, this velocity reaches the prescribed neighborhood of $Q$ at time $\tau$ without an intervening reflection. This follows by continuity and the strict interior position of the reference segment.

Consider the two phases modulo one
$$
 \left(\frac{t}{T(\ell)},\ 
       \frac{\delta(\ell)t}{2\pi T(\ell)}\right).
$$
For small $\ell>0$, if these phases are close to
$$
 \left(\frac{\tau_0}{T(0)},\
       \frac{\beta}{2\pi}+\frac{\delta(0)\tau_0}{2\pi T(0)}\right)
 \pmod 1 ,
$$
then with $k=\lfloor t/T(\ell)\rfloor$ the remaining time $t-kT(\ell)$ is close to $\tau_0$ and $k\delta(\ell)$ is close to $\beta$ modulo $2\pi$. The first reference phase is strictly between zero and one. Hence the same open phase neighborhood works on a sufficiently small closed interval of positive $\ell$ of positive length.

These frequencies satisfy the same nonconstant-mode test as in a disk. A constant combination would give
$$
 a+b\arccos(\ell/\sqrt B)=C\sqrt{B-\ell^2}
$$
on an interval. Differentiation forces $b=C\ell$ throughout, hence $a=b=C=0$. Section 5 of the main proof applied to these two phases guarantees a parameter in the chosen interval hitting the phase neighborhood at every sufficiently late $t$. Surjectivity at the $k$-th return supplies the required outgoing velocity. This proves eventual density for a source on the focal sphere when $q\ge2$.

When $q=1$, the same reflection calculation has $\ell=0$ and sends every velocity at $(0,\pm1)$ to the opposite focus in time $2\sqrt B$. At integer multiples of that time the front is a singleton. Its distance from the center is one in these units. These and only these sources fail. $\square$

## Scope and sources

The result concerns a fixed ellipsoid with two distinct axis lengths. It gives no classification for ellipsoids with more axis lengths or for general convex tables. The estimates address eventual density and supply no rate. The supporting sources in the [main proof](proof.md) apply here as well. The separated planar regimes and the planar classification are already in the cited preprint by Ferudun. The disk computation in the [October AIM review](https://github.com/MColbrook/AIM/blob/8729eab98bafe409b66c5e39253bf56569a62327/research/solution_reviews/2026-10-15-active-prs/170-source-scope-review_90_114.md#aim-251) is relevant to the two frequencies in Section 4. We derived the focal-sphere return directly from reflection. No general priority claim is made.
