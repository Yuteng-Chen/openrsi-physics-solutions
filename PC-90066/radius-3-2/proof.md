# A radius of 3/2 for scalar Hermitian fits of the 108-vertex quadric deletions

Yuteng Chen · Nanyang Technological University · PC-90066

**Statement.** Delete any four points from the 112-point collinearity graph of the elliptic quadric $Q^-(5,3)$. Write $A$ for the remaining adjacency matrix and $F=I-A/2$. Take any complex Hermitian $H$ with diagonal one and zeros at all distinct nonadjacent pairs. Define
$$
 d=\min_{D}\|H-DFD^*\|_F,\qquad L(H)=\operatorname{Tr}|H|^{1/2}
$$
over diagonal unitaries, counting both orientations of an edge in the Frobenius norm. For $0<d\le3/2$ we have
$$
 L(H)-L(F)\ \ge\ \sqrt{0.136d}-(0.205\cdot0.136+0.269)d\ >\ 0.
$$
At zero distance $L$ is unchanged. Thus on this closed neighborhood the cost in [Li, Proposition 9, (17)](https://arxiv.org/abs/2612.15316v1) is at least $L(H)^2/108>27.1>\vartheta(G)$, since the largest diagonal entry of $|H|^{1/2}$ dominates the mean. This treats one copy and scalar fits only. It leaves the unrestricted minimum graph order in [PC-90066](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012) unchanged.

**Attribution.** My [earlier comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/1112#issuecomment-7741184916) gave radius $3/4$ and the compression calculation. Xinglang Zhang and Zhiqing Cui in [review #1130](https://github.com/OpenRSI-Foundation/physics-commons/issues/1130) proved radius 1 using a spectral gap of 4 and a one-sided Perron estimate. I use both estimates below. The new step compares the fit to a matrix at known distance from the rank-22 matrices. This yields the stronger tail estimate needed for $3/2$. The [maintainer](https://github.com/OpenRSI-Foundation/physics-commons/issues/1112#issuecomment-7742638913) confirmed that the quantitative radius was outside the result listed under #1112.

## 1. Inputs

Conjugate by a nearest diagonal unitary, which exists by compactness, to write $H=F+E$ with $\|E\|_F=d$. Let $P$ project onto the kernel of $F$. In what follows $d>0$.

* By the [four-deletion proof](../proof.md) and [verifier](../verify.py), the nonzero eigenvalues are $-s$ with $s\ge121/9$ and $6-d_i$ for $1\le i\le21$, with $d_i\ge0$ and $\sum d_i^2\le27/4$. The same sources give $L(F)^2/108>27.1$ and $\vartheta(G)<27.045$.
* Section 1 of the [original radius proof](../supplement/radius/proof.md) and its [independent integer verification](../supplement/review/radius/README.md) give
$$
  \|PEP\|_F^2 \ge [108/1024-\epsilon(2+\epsilon)]d^2>(0.324d)^2,\qquad
  \epsilon=108/2^{21}.
$$
  This uses orthogonality to the phase tangent at a nearest conjugate and the two Gram inequalities for each of 34 representatives. We use the certified rational floor before rounding it down to 0.32.
* For clarity, the two inputs from [#1130](https://github.com/OpenRSI-Foundation/physics-commons/issues/1130) follow here. With $C$ the deleted adjacency matrix, the full adjacency $A_0$ satisfies $A_0^2=20I-8A_0+10J$. The deleted principal block of $(xI-A_0)^{-1}$ is
$$
 \frac{(x+8)I+C-10J/(30-x)}{(x-2)(x+10)}.
$$
  We have $2I+C\succeq J/2$. Indeed, if the positive and negative parts of a real vector have sums $p,q$ in magnitude, the quadratic form of $2I+C$ is at least $(p+q)^2/2-2pq$. For $-6<x<2$ the numerator above is positive definite since $x+6>0$ and $10/(30-x)<1/2$. The complementary minor identity excludes adjacency eigenvalues in this interval. Thus $6-d_i\ge4$.
* Let $\lambda=2(1+s)\ge260/9$ and take a nonnegative unit Perron vector $v$ of $A$. The entrywise inequality $A^2\le20I-8A+10J$ gives $(\lambda^2+8\lambda-20)\|v\|_\infty\le10\sqrt{108}$. The change $z_-$ in the least eigenvalue of $F$ is bounded above by $v^*Ev\le \sqrt{30}\|v\|_\infty d<0.55d$ using the variational principle and Cauchy–Schwarz on ordered edges. Only this upper bound is needed.

## 2. Distance to the rank constraint

Let $T$ retain the 22 eigenvalues of $H$ largest in magnitude and put $W=H-T$, $w=\|W\|_F$. Weyl's inequality separates these eigenvalues from the tail since $4-d>d$. We have $w\le d$ by comparison with the rank-22 fit $F$.

Define $Z=PEP/\|PEP\|_F$. The matrix $F+4Z$ is an orthogonal direct sum on the range and kernel of $F$. Its first summand has 22 singular values at least four. The second has Frobenius norm four and hence every singular value at most four. By the singular value formula for best low-rank approximation, the distance of $F+4Z$ from the matrices of rank at most 22 is exactly four, including ties. In particular
$$
 4\le\|F+4Z-T\|_F\le\|4Z-E\|_F+w,\qquad
 \|4Z-E\|_F^2=16+d^2-8\|PEP\|_F.
$$
Since $4-w>0$, squaring gives $8w\ge8\|PEP\|_F-d^2+w^2$, and so
$$
 w\ge (0.324-d/8)d\ge0.136d.
$$

## 3. Leading spectrum and trace cancellation

Pair the 22 leading eigenvalues with the nonzero ones of $F$ in signed order. Let $z_-,z_i$ denote their changes. Hoffman–Wielandt gives $z_-^2+\sum_i z_i^2+w^2\le d^2$. Equal traces imply $z_-+\sum_i z_i=-\operatorname{Tr}W$.

Put $g(x)=\sqrt{|x|}$, $c=1/(2\sqrt6)<0.205$. On each leading segment the sign is fixed. With $u=|x|\ge4$ and $v'=|x+z|\ge5/2$, the magnitude of the first-order Taylor remainder is exactly
$$
 \frac{z^2}{2\sqrt{u}(\sqrt{u}+\sqrt{v'})^2}\le0.020z^2.
$$
The centered derivative at $-s$ is negative with modulus below 0.342. At $6-d_i$ its modulus is at most $d_i/[4\sqrt6(2+\sqrt6)]<0.023d_i$ for $d_i>0$, and is zero for $d_i=0$. Their positive-sector vector has norm below $0.060$.

Writing $t=z_-/d\le0.55$, the possible centered linear loss divided by $d$ is bounded by
$$
 0.342\max(t,0)+0.060\sqrt{1-t^2}\le0.239.
$$
For $t\le0$ this is immediate. Otherwise the tangent upper bound $\sqrt{1-t^2}\le(1-0.55t)/\sqrt{1-0.55^2}\le1.198(1-0.55t)$ gives an increasing affine upper bound with endpoint below 0.239.

The remaining linear term is $-c\operatorname{Tr}W$. Each tail eigenvalue has modulus at most $w$, so $|\operatorname{Tr}W|\le\sqrt w L(W)$ and $L(W)\ge\sqrt w$. Combining all terms yields
$$
 L(H)-L(F)\ge\sqrt w-0.205w-0.239d-0.020d^2.
$$
Indeed $1-0.205\sqrt w$ is positive. The function $\sqrt w-0.205w$ increases up to $w=3/2$. Substitution of $w\ge0.136d$ gives the displayed claim, since $(0.205\cdot0.136+0.269)^2(3/2)<0.136$.
