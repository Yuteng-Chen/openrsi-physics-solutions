# An exact order threshold for edge-pattern certificates on strongly regular graphs

## Result and scope

For [PC-90066](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012) consider the [edge-pattern family](../proof.md) allowing arbitrary strong powers, square matrix coefficients, contractions on both sides, and every finite Schatten parameter $p\ge1$. The least order of **a strongly regular base graph for which a certificate of this family beats theta** is exactly **112**. This determines a restricted minimum. It does not rule out general fitting matrices, other capacity bounds, or smaller separating graphs. [Li, Theorem 10](https://arxiv.org/abs/2612.15316v1) gives the upper endpoint. Our contribution is the exclusion below it.

More precisely let $A$ be the adjacency matrix of a strongly regular graph on $n\le111$ vertices. Fix $j\ge1$ and put $N=n^j$. Suppose contractions $U_x,V_x$ indexed by the vertices of the strong power are concatenated into horizontal stacks $U,V$ and
$$
 U^*SV=\sum_{D\subseteq[j]}\left(\bigotimes_{i=1}^j A^{[i\in D]}\right)\otimes B_D,
 \qquad 0\ne B=B_\varnothing,
$$
where the $B_D$ are square complex matrices of common size and $A^0=I$. Then
$$
 (\|S\|_p^p/\|B\|_p^p)^{1/j}\ge\vartheta(G).
$$

## Graph reduction

An imprimitive strongly regular graph is a union of equal cliques or its complement. Indeed a disconnected strongly regular graph has zero common neighbors on nonedges, hence clique components. For these graphs the independence number equals the clique partition number, and hence theta. Restrict the displayed equation to an independent set raised to the $j$th power. Cross blocks are zero, so the same Schatten argument below with the size of this independent set in place of $N$ gives cost at least its size. This also handles empty and complete graphs.

For a primitive graph let $k,\lambda,\mu$ be degree and common-neighbor counts on edges and nonedges. Its adjacency spectrum is $k,r,-t$ with multiplicities $1,f,g$, where $0<r,t<k$. Indeed
$$A^2=(k-\mu)I+(\lambda-\mu)A+\mu J.$$
Here $0<\mu<k$ since nonadjacent vertices sharing all neighbors would give complete multipartite structure when $\mu=k$. The graph is connected and cannot be bipartite since a bipartite graph of diameter two is complete bipartite. Thus $k+fr=gt$. Put $H=1+k/t$. Then $\vartheta=n/H$. For the trace-one primal with zeros on edges use a positive rescaling of $I+\bar A/(1+r)$, where $\bar A=J-I-A$. The objective is $(n+r-k)/(1+r)=nt/(k+t)$ by $(k-r)(k+t)=n\mu$ and $rt=k-\mu$. The dual matrix $(n/H)I+(n/(k+t))A-J$ is positive semidefinite by the same spectrum.

### Exhaustive parameter list

The [integer enumeration](verify_srg.py) uses $5\le n\le111$ and $2\le k\le n-2$ since both graphs are connected regular of degree at least two. It ranges over $0\le\lambda\le k-2$ since $\lambda=k-1$ would give disjoint cliques. It tests
$$
 \mu=\frac{k(k-1-\lambda)}{n-k-1},\quad
 0<\mu<k,\quad n-2k+\lambda>0,\quad n-2k+\mu-2\ge0.
$$
These follow from counting two-step walks and taking the common-neighbor counts in the complement. Edge and triangle counts require $2\mid nk$ and $6\mid nk\lambda$. With $D=(\lambda-\mu)^2+4(k-\mu)$, the two roots are $(\lambda-\mu\pm\sqrt D)/2$. The trace gives
$$
 2f=n-1-\frac{2k+(n-1)(\lambda-\mu)}{\sqrt D},\qquad g=n-1-f.
$$
If the root is irrational its displayed numerator must vanish. We require positive integral multiplicities.

Finally for $h=\min(f,g)$ one has $n\le h(h+3)/2$. To see this, take the rank-$h$ spectral projector. It is in the span of $I,A,J$ and has constant positive diagonal. Its normalized columns on the unit sphere have at most two mutual inner products. No two columns coincide. Otherwise equality holds for every pair of the same adjacency type and connectivity of that graph makes all columns equal, impossible for a nonzero projector killing the constants. The degree-two polynomials obtained by multiplying the two inner-product differences at each point vanish on every other point but not there. Hence they are independent on the sphere. Restricting quadratics to the sphere removes at least one dimension, giving the stated bound. This leaves 177 parameter tuples, including potentially unrealizable ones. No existence catalogue is needed.

## Three spectral points

Set $q=p/(p+1)$, $h=1-q\in(0,1/2]$, and $\tau(M)=\operatorname{Tr}|M|^q$. For any affine matrix pencil $M(s)$ we claim
$$
 \tau(M(k))+f\tau(M(r))+g\tau(M(-t))\ge nH^{-h}\tau(M(0)).
$$
Assume $\tau(M(0))>0$. Divide the three values by $|s|^q\tau(M(0))$ to obtain $x,y,z$. Since $M(s)/s-M(u)/u=(1/s-1/u)M(0)$, Schatten subadditivity for the trace power, proved in the [main text](../proof.md), gives
$$x+y\ge a=(1/r-1/k)^q,\quad x+z\ge b=(1/t+1/k)^q,\quad y+z\ge c=(1/r+1/t)^q.$$
Write $X=k^q,Y=fr^q,Z=gt^q$. Then $Xx+Yy+Zz$ is bounded below by the minimum of
$$
 V_1=Ya+Zb,\quad V_2=Xa+Zc,\quad V_3=Xb+Yc,\quad
 V_4=\tfrac12[(X+Y-Z)a+(X+Z-Y)b+(Y+Z-X)c].
$$
If one weight dominates the sum of the others, use the corresponding pair of constraints. Otherwise the three coefficients in the last expression are nonnegative and yield the desired bound. [ThreePoint.lean](ThreePoint.lean) checks this argument including the endpoint identity. The numerical inequalities that follow are certified separately.

### Exact continuum check

For each tuple we check $H^h V_i\ge n$ on the entire interval. For $i=4$ double both sides. After expansion every term is $m u(H/u)^h$ with a signed integer multiplicity $m$ and positive $u$ obtained by multiplying the spectral magnitude by one unpowered distance. For example $Xa=(k/r-1)^q$. At $h=0$ the excess over the target is zero for rows 1, 3, 4 and $2(k/r-1)$ for row 2, by the trace identity.

Divide the excess by $h$. Apart from the endpoint excess divided by $h$, each term becomes $mu\,D(H/u,h)$ with
$$D(x,h)=(x^h-1)/h,\qquad D(x,0)=\log x.$$
This function increases in both arguments by monotonicity in $x$ and convexity of $x^h$ in $h$. On each dyadic cell use the lower left corner for positive coefficients and the upper right for negative ones, then multiply by the correct endpoint of the interval for $u$ according to sign. Divide the nonnegative endpoint excess by the cell's upper endpoint. The resulting lower bounds are all strictly positive.

For transparency, the code encloses $\sqrt D$ between consecutive multiples of $10^{-19}$ using integer square root. For mesh denominator $M$ a power of two, repeated outward-rounded integer square roots enclose $x^{1/M}$, then outward-rounded products enclose all $x^{j/M}$. At zero it uses $\log x\ge M(1-x^{-1/M})$. All remaining arithmetic uses exact fractions. The adaptive mesh needs only $M=2,4,8$ for 81, 95 and 1 tuples respectively. This is an interval proof, including arbitrarily large $p$. Run `python3 -B verify_srg.py` and compare with [the log](check.log). Run `lean -DwarningAsError=true ThreePoint.lean` with Lean 4.35.0 for [the algebra check](lean.log).

## Tensorization and sharpness

Diagonalize $A$ in each coordinate and apply the pencil estimate successively. Each coordinate supplies $R=nH^{-h}$. For $B=W\Sigma Z_0^*$ replace $U_x,V_x$ by $U_x W\Sigma^{p/2},V_x Z_0\Sigma^{p/2}$ so the new constant block is $\Sigma^{p+1}$. By the Hilbert–Schmidt stack and Schatten product bounds in the [main proof](../proof.md),
$$R^j\|B\|_p^p\le(N\|B\|_p^p\|S\|_p)^q.$$
Thus the per-use cost is at least $n(R/n)^{p/q}=n/H$, since $p/q=1/h$.

At order 112 the point graph of the elliptic quadric has $k=30,r=2,t=10,f=90,g=21$ and theta 28. For $F=I-A/2$ the nonzero eigenvalues are $-14$ and 21 copies of 6. The diagonal of $|F|^{1/2}$ is constant by the adjacency algebra. Li's Proposition 9 gives the cost $(\sqrt{14}+21\sqrt6)^2/112<28$ at $p=1$, with one coordinate and scalar blocks. This is in the specified family by scaling the factor columns to unit norm. This establishes sharpness.

## Cross-check

[second.py](second.py) independently enumerates by the nonedge common-neighbor parameter and the squared trace equation with a sign test. It constructs the four expressions from reciprocal distances, using 160-bit Arb intervals on a fixed mesh of eight cells. Run `python3 -B second.py` with python-flint 0.9.0. The [result](second.log) agrees with the pure rational calculation.
