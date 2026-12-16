# Spectral audit and multiplicities

This independent AI-assisted recheck covers the Fourier ring and auxiliary port of [Pioge, Cerf and Novo, Section V](https://arxiv.org/pdf/2612.04308v1#page=10). The mathematical claims considered here allow internal entanglement. The audit found no counterexample to the proposed eigenvalue formulas or the leading asymptotic optimum. The statements below specify the internal dimension, zero eigenvalues, endpoint conventions and a separate exact computation.

## Normalization and representation convention

Write $q$ for the ring size, $n=q+1$, $d$ for the finite common internal dimension, $G$ for the unscaled spatial Gram matrix and $t$ for the transmittance. For orthogonal input ports the expectation of the simultaneous spatial and internal symmetrizer on the ordered input is $1/n!$. Only its identity term survives. The squared norm of the symmetrized vector before normalization is also $1/n!$ since the symmetrizer is an orthogonal projection. The projection onto accepted spatial modes commutes with simultaneous permutations. Thus, after normalization, the internal acceptance operator uses the **sum** of permutations. If the unscaled projected spatial vector is $x$ and standard permutations send a tensor at site $i$ to site $g(i)$, the summands are $\langle x,R(g)x\rangle R_{\rm int}(g)$. Inverting the permutation in both representations gives the alternative indexing by output labels. In a real orthonormal model of an irreducible type of dimension $D$, a spatial component $v$ contributes $n!\,\bar v v^T/D$ by matrix coefficient orthogonality. Thus the attaining internal vector in those coordinates is proportional to $\bar v$.

The physical acceptance operator is $q!(1-t)B/q^q$, where $B=M(G)/q!$ is the normalized operator used below. Its symmetric eigenvalue gives the identical-photon probability after this same scaling. At $t=1$ the physical operator vanishes and the ratio is undefined. The unscaled matrix remains meaningful. With $d=1$ only the symmetric eigenvalue occurs and the enhancement ratio is one wherever defined. For any fixed $d\ge2$ all the types below occur.

## Multiplicities and zeros

For $0\le r\le\lfloor n/2\rfloor$ put
$$
 h_r=\binom{r+d-1}{r}\binom{n-r+d-1}{n-r},\qquad h_{-1}=0,
 \qquad \mu_r=h_r-h_{r-1}.
$$
The symmetric value $1+nt^q$ has branch multiplicity $\mu_0$. The constant value $1$ has branch multiplicity $\mu_1$. Each nonzero branch
$$
 \frac{q\binom{q}{r-1}[(q+1)k-(r-1)(q-r+1)]}
 {k(q-k)\binom qk}\,t^k,
 \qquad 1\le k<q,\quad 1\le r\le\min(k+1,q-k)
$$
has branch multiplicity $\mu_r$. At coincidences sum the branch multiplicities. The zero eigenvalue has multiplicity $d^n-\operatorname{rank}B$, where
$$
 \operatorname{rank}B=
 \begin{cases}
 \binom{n+2d-1}{n}-n\binom{n+d-1}{n}, & t>0,\\
 d\binom{q+d-1}{q}, & t=0.
 \end{cases}
$$

To justify these counts, an equivariant map from the permutation module of $r$-subsets to the internal tensor space is determined by the image of one fixed subset. This image can be any vector invariant under $S_r\times S_{n-r}$, since transporting an invariant vector by a permutation is independent of the transport chosen. Its dimension is $h_r$ by counting label histograms separately within and outside the subset. The module of $r$-subsets contains each type from zero through $r$ once by the subset decomposition. Subtracting the previous count gives $\mu_r$ copies of type $r$ in the internal tensor space. The coefficient operator vanishes on other irreducible types by orthogonality.

For $t>0$ each type $r\ge1$ has one nonzero direction per $r-1\le k\le q-r$ in each copy, including the constant direction when $r=1$. The count is $n+1-2r$. The bracket in the numerator is positive since $r-1\le k$ and $q-r+1\le q$. Distinct $k$ are distinguished by the cyclic shift even if numerical eigenvalues agree. The trivial type contributes one direction since both endpoint components are on its unique line. Hence the rank is
$$
 \sum_{r=0}^{\lfloor n/2\rfloor}(n+1-2r)\mu_r-n\mu_0
 =\sum_{j=0}^n\binom{j+d-1}j\binom{n-j+d-1}{n-j}-n\mu_0.
$$
The convolution counts degree-$n$ monomials in $2d$ variables. At $t=0$ only the symmetric and constant terms survive, giving $h_1$.

## Separate trace calculation

The script [trace_audit.py](trace_audit.py) recovers each coefficient from complementary permanents. It does not import any other verifier. It uses exact integers and fractions with Python 3.10 or later, and can be run as `python3 -B trace_audit.py`. See [the recorded output](trace_audit.log).

Let $T_j$ be the trace of $B$ on binary words with $j$ marked sites. The diagonal term of the word marked at $J$ sums the permutations preserving $J$, so
$$
 T_j=\frac{1}{q!}\sum_{|J|=j}\operatorname{per}G[J]\,\operatorname{per}G[J^c].
$$
For $1\le r\le\lfloor n/2\rfloor$, $T_r-T_{r-1}$ is the trace on one copy of type $r$. The coefficient of $t^k$ in this difference is exactly the eigenvalue coefficient of that branch, since a fixed $k$ contributes one rank-one term in that type. This audit uses the rank-one and character decomposition. Its coefficient computation bypasses the harmonic projector, the terminating sum and the pole splitting formulas.

For a ring subset $S$ with $m$ sites and pole indicator $p\in\{0,1\}$, the single-color output polynomial is $X^p\prod_{a\in S}(\sqrt t X+z^aY)$ with $z=e^{2\pi i/q}$. Its squared Fock norm, equal to the permanent for this group, has coefficient
$$
 [t^s]\operatorname{per}G[S\cup\text{selected pole}]
 =(s+p)!(m-s)!\,|e_{m-s}(z^a:a\in S)|^2.
$$
Here $e_j$ is the elementary symmetric polynomial. The script enumerates the subset containing the pole and uses both assignments of colors, including two distinct words when the group sizes agree. Cyclic rotation multiplies each homogeneous elementary symmetric function by a phase, permitting one representative per orbit. The resulting number of words is checked at every weight. Products are evaluated modulo $z^q-1$, then reduced modulo the cyclotomic polynomial $\Phi_q$ and required to be scalar. Every trace coefficient agrees for $2\le q\le16$, including 428 nonconstant branches outside the symmetric type. Sampled internal dimensions are $1,2,3,4,n$. The latter checks verify the rank arithmetic. The multiplicity argument above applies to all $d$.

## Other proof checks

* The two cyclic shift conventions give opposite exponents. Both identify only $k=0,q$ among the distinct levels. At $k=0$ the type-one component has squared norm $q/n$, yielding the constant eigenvalue. Only the symmetric component combines with $k=q$.
* The terminating sum has indices from zero through $r-1$. Its denominator parameter $k-q-r+1$ is at most $-r$ for $k<q$, so it has no zero rising factorial in the stated range. When $2r=q+1$, only the lower ring type $r-1$ contributes after adjoining the pole. Substitution at $k=r-1$ gives coefficient $q$.
* For $s=r-1\ge1$, the adjacent difference in the coefficients has the sign of $(q-2s+1)[(q+1)k-s(q-s+1)]$. The second factor is at least $s^2>0$. This permits maximizing over types before optimizing $t$.
* With $L=\log(q+1)$ the small-$k$ peak is bounded by $(k+1)e^{-kL/q}\le qe^{L/q}/(eL)$. At $k=\lfloor q/\log q\rfloor$ its exact exponential factor has logarithm $(k/q)[\log(k/(q-k))-L]=-1+o(1)$. For $k\ge q/2$ the coefficient is at most $q+1$ and $t^k\le t^{q/2}$ on the physical interval. The resulting upper bound $\sqrt{q+1}/2$ is $o(q/\log q)$. The symmetric and constant branches cannot alter the asymptotic conclusion. This proves the reported leading equivalent within the given family.
