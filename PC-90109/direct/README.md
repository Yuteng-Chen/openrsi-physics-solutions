# Independent check from the outgoing Fock amplitudes

Run **python3 -B fock_gram.py** with assertions enabled, using Python 3.10 or later and only the standard library. The [recorded check](fock_gram.log) covers all label counts through six photons, up to three labels at seven and eight photons and up to two labels at nine through eleven photons. Counts equivalent by renaming labels are tested once. This gives 61 sectors, including the sector of six distinct labels. All algebraic comparisons are exact. The script imports no code from the proposed derivation.

## From the device to row Gram matrices

Fix internal counts $c=(c_1,\ldots,c_d)$, all positive and summing to $n=q+1$. Each input word with these counts specifies one orthonormal state since the spatial labels differ. For accepted outputs let $a_i$ count the photons of color $i$ in the second mode. Up to a common amplitude $\sqrt{1-t}/q^{q/2}$, a word $w$ produces the polynomial
$$
 X_{w_A}\prod_{j=0}^{q-1}(\sqrt t X_{w_j}+z^j Y_{w_j}),\qquad z=e^{2\pi i/q}.
$$
Each monomial $X^{c-a}Y^a$ has squared norm $D_a=\prod_i(c_i-a_i)!a_i!$. Write $F_{aw}$ for its coefficient at $t=1$ in this stripped polynomial. Its actual power of $t$ is $t^{k_a/2}$ where $k_a=q-\sum_i a_i$. The evaluation at one is purely algebraic since the common amplitude has already been removed.

The squared singular values of the weighted map give the unscaled event eigenvalues. Their nonzero multiset equals that of
$$
 \operatorname{diag}(D_a t^{k_a}) FF^*
$$
by exchanging the two factors of a matrix product. This remains valid at zero. The script constructs every column by multiplying the optical factors, and computes all the entries of $FF^*$ by conjugating the second row in each dot product. It confirms that these entries are rational integers and vanish between distinct values of $k_a$ modulo $q$. Consequently each interior row block scales by a single power $t^k$. The joint endpoint block has exactly one row at $k=q$, so its characteristic polynomial is affine in $t^q$ and is determined by the two evaluations at zero and one. Newton identities compute the characteristic polynomials of these small row blocks. No assumptions about subset projections are used to construct them.

## Comparison with the prediction

Let $h_r=[x^r]\prod_i(1+x+\cdots+x^{c_i})$. The predicted multiplicity of type $r$ in the word space is $h_r-h_{r-1}$ for $1\le r\le n/2$. Indeed the dimension of equivariant maps from the $r$-subset space to words counts permutation orbits on pairs of a subset and a word. These are classified by the color counts inside the subset, giving $h_r$. Subtracting the preceding dimension isolates type $r$ by the multiplicity-free subset decomposition. Thus the expected row roots at interior $k$ are $q!a_{k,r}$ with those multiplicities for $1\le r\le\min(k+1,q-k)$, padded with zeros. At the endpoints use $q!(1+nt^q)$ once and $q!$ with multiplicity $d-1$. Equal values are retained with full multiplicity. The check matches the whole polynomial against the prediction, including signs and normalization.

## Exact arithmetic and polarization test

For speed a polynomial $\sum b_i z^i$ with nonnegative coefficients is encoded as $\sum b_i B^i$ modulo $B^q-1$ before reduction by the cyclotomic polynomial. If there are $N$ input words, each column has total coefficient mass at most $2^q$ and each row dot product at most $N4^q$. The packing base exceeds this bound. Thus no digit carries distort the cyclic convolution. Polynomial long division after unpacking tests equality at the chosen primitive root of unity.

The six-site three-V input is checked by applying each block of $F^*\operatorname{diag}(D_a)F$ directly to its input coefficients. Adding twice the sum of all fifth roots to each coefficient permits nonnegative packing with a separately checked larger base. The squared norm is 150 before normalization. Only $k=2$ survives, with eigenvalue 600 before multiplication by $t^2$. With the specified forward Fourier phases the conjugated input instead has zero accepted amplitude. At six photons the largest unrestricted peak raised to the fifth power is 3, while that of the two-V sector is $4/3$.

## Scope of the audit

The optical tests control the continuous parameter but only the finite sizes and sectors listed above. For the all-size [separation](separation.md), the script separately checks the small exceptional sizes by rational arithmetic. For the asymptotic result, the low branch is bounded by $(k+1)\exp(-k\log(n)/q)$ and is asymptotically attained at $k=\lfloor q/\log q\rfloor$. The higher branches are at most $\sqrt n/2=o(q/\log q)$. This last argument uses the general spectrum formula. No claim about arbitrary interferometers or about unentangled enhancements follows.

