# A two-branch formula for faithful qubits at order one-half

This optional lemma concerns $Q_{1/2}$, distinct from the minimum over orders. It uses the projective width $h$, trace distance $T$, $w=h/2$ and $t_0=\tanh(w/2)$ of the main proof. Assume $h>0$ and $0<T\le t_0$.

For faithful qubits the **sharp half-order envelope** is
$$
 \min Q_{1/2}=\min\left\{
 1-\frac{T^2}{1+T/\sinh(w/2)},\quad
 \sqrt{1-Tt_0}\right\}.
$$
The two branches come respectively from equal spectra and from a commuting pair. The equal-spectra branch is strictly smaller on part of the interior when $\cosh(w/2)>1+\sqrt2$.

**Proof.** Write the qubit states using Bloch vectors $r,s$, put $\xi=\sqrt{1-|r|^2}=2\sqrt{\det\rho}$, $\eta=\sqrt{1-|s|^2}=2\sqrt{\det\sigma}$, and set $x=(\xi+\eta)/2$. The generalized eigenvalues are $e^{c\pm w}$, where $c=\log(\xi/\eta)$ by the determinant ratio. Taking the trace of $\sigma^{-1}\rho$ gives $1-r\cdot s=\xi\eta\cosh w$. Since $4T^2=|r-s|^2$, we obtain
$$
 \xi\eta=(x^2+T^2)\operatorname{sech}^2(w/2)
         =\frac{2T^2}{\cosh w-\cosh c}.
$$
Thus $x$ increases strictly with $|c|$. The feasibility bound (4) in the main proof gives $\cosh c\le\cosh w-T\sinh w$. Equality occurs for the commuting extremal mixtures with $u=1$. Conversely on that boundary the decomposed states $\tau_\pm$ have distance one, forcing orthogonal supports and hence commutation. The minimum $|c|=0$ is also attainable. Take $\xi=\eta=T/\sinh(w/2)$ and vectors on the sphere of radius $\sqrt{1-\xi^2}$ separated by $2T$. This is possible precisely because $T\le t_0$. The displayed determinant and trace identities then give the specified width.

For a trace-one positive qubit, $\sqrt\rho=(\rho+\xi I/2)/\sqrt{1+\xi}$ by Cayley-Hamilton. The resulting expression is
$$
 Q_{1/2}=\frac{2+\xi+\eta-(\cosh w-1)\xi\eta}{2\sqrt{1+\xi+\eta+\xi\eta}}
 =\frac{1+x-(1-y)(x^2+t)}{\sqrt{1+2x+y(x^2+t)}},
 \qquad y=\operatorname{sech}^2(w/2),\quad t=T^2.
$$
Its derivative with respect to $x$, multiplied by the positive cube of the denominator, is
$$
 t-(1-y)(x+3x^2+yx^3+ytx).
$$
This is strictly decreasing. The minimum is attained at one of the two endpoints just constructed, with no interior minimizers between distinct endpoints. Substituting the equal spectra gives the first branch. At the other endpoint, the half-order formula in Section 5 of the main proof gives $\cosh(c/2)/\cosh(w/2)=\sqrt{1-Tt_0}$.

To compare branches, write $D=\cosh(w/2)$ and $k=T/t_0$. The first squared minus the second squared is
$$
 \frac{(D^2-1)k(1-k)}{D^2(D+k)^2}
 \left[D^2+(2D-D^2)k+(1-D^2)k^2\right].
$$
The bracket is concave in $k$, positive at zero, and at one has value $1+2D-D^2$. Hence for $D\le1+\sqrt2$ the commuting branch is strictly smaller throughout $0<k<1$. For $D>1+\sqrt2$ the bracket has exactly one root in this interval, and the equal-spectra branch is strictly smaller between that root and one. The endpoint $k=1$ gives equal values.

This proof supplies an envelope for one fixed order. It makes no claim about arbitrary optimizing Chernoff orders for interior qubit pairs.
