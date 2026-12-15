# A sharp trace-distance refinement of the projective Chernoff bound

## 1. Result and scope

For distinct positive definite density matrices $\rho,\sigma$ of any finite dimension put
$$
a=\lambda_{\min}(\sigma^{-1/2}\rho\sigma^{-1/2}),\quad
b=\lambda_{\max}(\sigma^{-1/2}\rho\sigma^{-1/2}),\quad
h=\log(b/a),\qquad T=\tfrac12\|\rho-\sigma\|_1 .
$$
Write $Q_s=\operatorname{Tr}\rho^s\sigma^{1-s}$ and $Q=\min_{0\le s\le1} Q_s$. All logarithms are natural. The order bounds $a\sigma\le\rho\le b\sigma$ and normalization give $0<a<1<b$.

**Theorem.** For every order $0\le s\le1$,
$$
1-Q_s\ \le\ T\left(\frac{1-a^s}{1-a}-\frac{b^s-1}{b-1}\right)
\ \le\ T\tanh(h/8). \tag{1}
$$
The first bound is sharp at every feasible triple $(a,b,T)$ simultaneously for all orders. The second gives the exact lower envelope
$$
\min Q=1-T\tanh(h/8),\qquad 0<T\le t_0:=\tanh(h/4), \tag{2}
$$
where $h,T$ are fixed and the dimension can be chosen freely. Dimension three suffices, as does every prescribed dimension at least three. Dimension two suffices on the upper boundary $T=t_0$. No assertion about the interior envelope restricted to qubits is needed.

In particular $Q\ge 1-t_0\tanh(h/8)=\operatorname{sech}(h/4)$ as in [PC-90058](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090058). The improvement is strict for $T<t_0$. At $h=0$ the states coincide and $T=0,Q=1$. Sections 4–5 characterize equality and prove a dimension-independent stability estimate with optimal exponent.

**Prior work.** The original question is the [remark following Proposition 20 of Reeb, Kastoryano and Wolf](https://arxiv.org/pdf/1102.5170#page=24). The [proposal, #974](https://github.com/OpenRSI-Foundation/physics-commons/issues/974), points to [Willy Nilsson's earlier written solution](https://github.com/WillyNilsson/open-math-agents/blob/134ea6ab39bf586c6bcbefcdeef1b16146388d1f/research/physics/2026-12-11-exact-affinity-range/chernoff/CHERNOFF_THEOREM.md) via the discussion of [#483](https://github.com/OpenRSI-Foundation/physics-commons/issues/483). It gives both the projective result and an oscillation-of-logarithms bound. We do not claim the first solution. The aim here is a different constraint, the sharp joint dependence on $h,T$, with rigidity and stability. No ordering relative to the logarithmic-width refinement is asserted.

The fixed-endpoint coefficient and the three-point extremizer in the classical case follow from [Binette, Theorem 1](https://arxiv.org/pdf/1805.05135), applied to $f(u)=1-u^s$. See also [Hirche and Tomamichel, §5.1](https://arxiv.org/pdf/2306.12343#page=30) for reverse Pinsker inequalities using their integral divergences. We derive the estimate directly for the Petz trace expression and give all steps of the two-parameter optimization below. These comparisons do not establish exhaustive priority.

## 2. A noncommutative secant estimate

For $0<r<1$, the derivative of the matrix power at $X>0$ is the positive, trace-self-adjoint linear map
$$
D_{r,X}(Y)=c_r\int_0^\infty \lambda^r(X+\lambda I)^{-1}Y(X+\lambda I)^{-1}\,d\lambda ,
$$
where $c_r^{-1}=\int_0^\infty u^{r-1}/(1+u)\,du$. Indeed substitution on each eigenvalue gives $X^r=c_r\int_0^\infty \lambda^{r-1}X(X+\lambda I)^{-1}\,d\lambda$. Differentiation is dominated locally by a constant times $\lambda^r/(m+\lambda)^2$ for a common positive spectral lower bound $m$. Positivity of the derivative implies order monotonicity by integration on a segment. Also $D_{r,X}(X^{1-r})=rI$ by scalar differentiation.

Put $\Delta=\rho-\sigma$, $X=\sigma+t\Delta$, $A=1+t(a-1)$, $B=1+t(b-1)$ for $0\le t\le1$. Then $X/B\le\sigma\le X/A$. For $0<s<1$, applying the power $1-s$ and then the derivative above yields
$$
 sB^{s-1}I\le M:=D_{s,X}(\sigma^{1-s})\le sA^{s-1}I .
$$
The positive and negative parts of $\Delta$ both have trace $T$. Thus
$$
\frac{d}{dt}\operatorname{Tr} X^s\sigma^{1-s}
=\operatorname{Tr}\Delta M\ge Ts(B^{s-1}-A^{s-1}).
$$
Integrate from zero to one to obtain the first inequality of (1). For $s=0,1$ it is immediate.

For later use, equality at any interior order occurs exactly when the states commute and all their simultaneous likelihood ratios lie in $\{a,1,b\}$. To see necessity, equality in the integral forces both nonnegative trace slacks to vanish at every $t$ by continuity. Let $P_\pm$ project onto the supports of $\Delta_\pm$. At $t=1$ this gives
$$
 D_{s,\rho}\big(\sigma^{1-s}-(\rho/b)^{1-s}\big)P_+=0 .
$$
If $Y\ge0$ and $D_{r,X}(Y)v=0$, the integral of the nonnegative squared norm of $Y^{1/2}(X+\lambda I)^{-1}v$, with positive weight, is zero. Continuity and multiplication by $\lambda$ before passing to infinity give $Yv=0$. Also, for $U\ge V>0$, $(U^r-V^r)v=0$ implies $(U-V)v=0$ by writing the power difference as the integral of $D_{r,V+t(U-V)}(U-V)$ and using the same argument. Consequently $(b\sigma-\rho)P_+=0$. The upper slack similarly gives $(\rho-a\sigma)P_-=0$. Hence $\sigma P_+=\Delta_+/(b-1)$ and $\sigma P_-=\Delta_-/(1-a)$. The two subspaces reduce both states, which coincide on the orthogonal remainder. Conversely these three blocks give equality by direct substitution.

## 3. Optimal coefficient at fixed projective width

Write $x=-\log a$, $y=\log b$, so $x+y=h$. Define
$$
g(s,x)=\frac{1-e^{-sx}}{1-e^{-x}},\qquad
C(s,x,y)=g(s,x)+g(1-s,y)-1 .
$$
This $C$ is exactly the bracket in (1). We show its unique maximum for fixed $h>0$ occurs at $x=y=h/2$, $s=1/2$.

For $0<v<1$, put $H_v(z)=(g(v,z)-v)/z$. Elementary differentiation gives
$$
 \frac{\partial_x g(s,x)}{\partial_s g(s,x)}=H_{1-s}(x).
$$
We need two comparisons for $1/2\le v<1$ and $0<x<y$,
$$
 H_{1-v}(x)\ge H_v(x)>H_v(y). \tag{3}
$$
Let $U$ have density proportional to $e^{-zu}$ on $[0,1]$. Then
$$
 H_v(z)=\mathbb E_z[\min(v,U)-vU].
$$
Indeed both sides vanish at $v=0,1$ and have second derivative $-ze^{-zv}/(1-e^{-z})$. For $u\le1/2$ the kernel at $1-v$ is at least the kernel at $v$, and their difference is antisymmetric under $u\mapsto1-u$. Pairing gives the first comparison.

For the second, condition on $u=\min(U,1-U)$. The conditional probability of the larger point is $p=1/(1+e^{z(1-2u)})$. The conditional mean of the kernel at $v$ equals
$$
 m_z(u)=
 \begin{cases}
 u[(1-v)+(2v-1)p],&u\le 1-v,\\
 (1-v)[u+(1-2u)p],&u\ge 1-v .
 \end{cases}
$$
It is nonincreasing in $z$ and strictly increasing in $u$ on the interior. The pieces agree at the join, and the derivative of the second bracket is $1-2p+2z(1-2u)p(1-p)>0$. The folded density is proportional to $\cosh(z(1/2-u))$. The ratio of the density for $y$ to that for $x$ is strictly decreasing in $u$, since $z\tanh(zw)$ increases in $z$ for $w>0$. Thus $\mathbb E_y m_x<\mathbb E_x m_x$ under the folded laws, by the strictly negative covariance of an increasing and a decreasing function of a continuous variable. This follows also by multiplying their differences on two independent draws. Since $m_y\le m_x$, (3) follows.

By symmetry take $0<x<y$. At fixed endpoints the strictly concave function of $s$ vanishes at both ends and has an interior maximizer $s_*$. It satisfies $s_*>1/2$ because $\partial_s g(1/2,z)=z/(2\sinh(z/2))$ strictly decreases with $z$. At the maximizer the two first-argument derivatives of $g$ agree at a positive value $D$. The implicit function theorem applies since $\partial_s^2 C<0$. Differentiating the optimized value with $y=h-x$ gives
$$
 \frac{d}{dx} C(s_*,x,h-x)=D[H_{1-s_*}(x)-H_{s_*}(y)]>0
$$
by (3). Symmetry now forces balance and then the unique optimizing order is $1/2$. Substitution gives $2g(1/2,h/2)-1=\tanh(h/8)$.

## 4. Feasibility, attainment and equality

Set $q=(1-a)/(b-a)$, $p=bq$, $d=p-q$. Then
$$
 \tau_+=\frac{\rho-a\sigma}{1-a},\qquad
 \tau_-=\frac{b\sigma-\rho}{b-1}
$$
are states and $\rho=p\tau_++(1-p)\tau_-$, $\sigma=q\tau_++(1-q)\tau_-$. Hence $T=d\,T(\tau_+,\tau_-)\le d$, with $T(\cdot,\cdot)$ denoting trace distance. For $w=h/2$ and $c=\tfrac12\log(ab)$ we have $a=e^{c-w}$, $b=e^{c+w}$ and
$$
 d=\frac{\cosh w-\cosh c}{\sinh w}\le\tanh(w/2)=t_0,\qquad
 p+q-1=-\frac{\sinh c}{\sinh w}. \tag{4}
$$
Conversely for any $0<T\le d$, set $u=T/d$. Take the diagonal states
$$
 \rho=(up,u(1-p),1-u),\qquad
 \sigma=(uq,u(1-q),1-u).
$$
Omit the last coordinate when $u=1$. The ratios on the first two coordinates are $b,a$ and their distance is $T$. Equality holds in the first inequality of (1) for every order. Any occupied coordinate can be split proportionally to increase the dimension while retaining faithfulness. Choosing $c=0$ yields (2), with equality at order $1/2$.

In fact, for $T>0$ equality in (2) requires simultaneous saturation of both inequalities in (1) at a minimizing order, which exists by continuity. By Sections 2–3 the states commute, the order is $1/2$ and the ratios are in $\{e^{-w},1,e^w\}$. These conditions also suffice. Equality in the original projective bound requires additionally $T=t_0$, so there is no mass in the ratio-one block. Equivalently all such pairs are
$$
 \rho_*=p_0\omega_++q_0\omega_-,\qquad
 \sigma_*=q_0\omega_++p_0\omega_-,
 \quad p_0=(1+t_0)/2,\quad q_0=(1-t_0)/2, \tag{5}
$$
for density matrices $\omega_\pm$ with orthogonal supports spanning the space. Indeed grouping equal ratios forces these weights by normalization and the normalized states on each block coincide.

## 5. Stability with optimal exponent

Fix $h>0$ and define
$$
 \delta=Q-\operatorname{sech}(h/4),\qquad
 \epsilon=\delta/\tanh(h/8).
$$
There is an exact extremizing pair (5) **in the original dimension**, at the same projective distance, with
$$
 T(\rho,\rho_*)+T(\sigma,\sigma_*)\le
 \sqrt{\epsilon^2+2\epsilon/\sinh w}+\sqrt{2\epsilon/t_0}. \tag{6}
$$
In particular, the bound is $O_h(\sqrt\delta)$ uniformly in dimension.

Indeed (2) gives $0\le t_0-d\le t_0-T\le\epsilon$. Formula (4) yields
$$
 |p-p_0|+|q-q_0|
 =\max\{|p+q-1|,|d-t_0|\}
 \le\sqrt{\epsilon^2+2\epsilon/\sinh w},
$$
since $\cosh c-1=(t_0-d)\sinh w$. Replacing just the weights in the two mixtures by $p_0,q_0$ costs at most this much in summed trace distance.

Let $P_+$ be the spectral projector of $\tau_+-\tau_-$ on its nonnegative spectrum and $P_-=I-P_+$. Put $e_\pm=1-\operatorname{Tr}P_\pm\tau_\pm$. Both subspaces are nonzero because $T>0$. Each compression $P_\pm\tau_\pm P_\pm$ is positive definite on its subspace. A zero quadratic form there would force both states to vanish on that vector by the spectral sign, contradicting faithfulness of their mixture. The sum of the errors satisfies
$$
 e_++e_-=1-T(\tau_+,\tau_-)=1-T/d\le1-T/t_0\le\epsilon/t_0 .
$$
Take $\omega_\pm=P_\pm\tau_\pm P_\pm/(1-e_\pm)$. Then $T(\tau_\pm,\omega_\pm)\le\sqrt{e_\pm}$. To see this, purify the state by its spectral decomposition and project the first factor, normalizing the result. The two unit vectors have overlap $\sqrt{1-e_\pm}$, hence trace distance $\sqrt{e_\pm}$ by diagonalizing in their span. Partial trace cannot increase this distance, by trace-norm duality with operator-norm contractions. Replacing the component states after the weight change therefore costs at most $\sqrt{e_+}+\sqrt{e_-}$ in the sum, giving (6).

**Optimality of the exponent.** Take the two-outcome example from Section 4 with fixed $w>0$, $u=1$ and $c\to0$ nonzero. Its order-half overlap is
$$
 Q_{1/2}=\sqrt{pq}+\sqrt{(1-p)(1-q)}
 =\frac{\cosh(c/2)}{\cosh(w/2)} .
$$
Consequently $0<\delta\le(\cosh(c/2)-1)/\cosh(w/2)=O_h(c^2)$. Any faithful extremizer (5) in dimension two satisfies $\rho_*+\sigma_*=I$. The triangle inequality therefore bounds the left side of (6) below by $\tfrac12\|\rho+\sigma-I\|_1=|\sinh c|/\sinh w$. No exponent greater than $1/2$ can hold, even for qubits.

The assertions are for the finite-dimensional faithful setting of the problem. They do not require numerical optimization or a limit in the number of copies.
