# A six-photon polarization state exceeding the two-V family

[Pioge, Cerf and Novo, arXiv:2612.04308v1, Sec. V, p. 12](https://arxiv.org/pdf/2612.04308v1#page=12) ask whether their state family is optimal for their interferometers. In their one-photon-per-input setup take $q=5$, $n=6$. The following state has three photons of each polarization. Its optimum ratio is $3^{1/5}$, strictly above the two-V family value in Eq. (72). This answers the question after Eq. (73) in the negative while leaving the optimization within the two-V sector untouched. This example uses entanglement and does not resolve the product-state minimum in PC-90109.

## State and accepted amplitude

Use the five ring ports $0,\ldots,4$ and the auxiliary port $A$. Write $|J\rangle$ for the word with V at $J$ and H elsewhere. Put $z=e^{2\pi i/5}$, $a=z^i$, $b=z^j$, $J_{ij}=\{A,i,j\}$, and
$$
 w(a,b)=ab\left(2-(a/b)^2-(b/a)^2\right).
$$
Take the input
$$
 |\psi\rangle=\frac1{\sqrt{150}}\sum_{i<j} w(a,b)
 (|J_{ij}\rangle-|J_{ij}^c\rangle).
$$
Indeed $w(a,a)=0$ and $w$ is symmetric. By summing over all ordered pairs of fifth roots and retaining only powers divisible by five, $2\sum_{i<j}|w(a,b)|^2=25\cdot6=150$.

Denote creation variables for output $0H,1H,0V,1V$ by $x,y,u,v$. Write $s=\sqrt{\eta}$. Strip off the common amplitude $\sqrt{1-\eta}/5^{5/2}$. Restricted to the two accepted modes the auxiliary maps H to $x$ and V to $u$, and ring port $j$ maps H to $sx+z^jy$ and V to $su+z^jv$. Denote the resulting map by $F$. A monomial in these variables has squared Fock norm the product of its exponent factorials.

For one pair write $C$ for the three remaining ring phases. Then
$$
 P_{ij}=F|J_{ij}\rangle=u(su+av)(su+bv)\prod_{c\in C}(sx+cy).
$$
The complement exchanges $x\leftrightarrow u$ and $y\leftrightarrow v$. The output of the unnormalized state is their antisymmetric weighted sum. Shifting all ring indices by one multiplies each contribution of total $y,v$ degree $r$ by $z^{2+r}$, including the factor from $w$. Thus $r=3$ is the only surviving degree and every term carries $s^2=\eta$. There are three photons of each polarization. Antisymmetry reduces the four possible monomials to two coefficients.

* The coefficient of $x^3v^3$, divided by $\eta$, is $-\sum_{i<j}w(a,b)/(ab)=-25$ since $\prod_{c\in C}c=1/(ab)$.
* The coefficient of $x^2yuv^2$, divided by $\eta$, is
$$
 \sum_{i<j}w(a,b)\left[ab\sum_{c\in C}c-(a+b)\sum_{\{c,d\}\subset C}cd\right]
 =-\sum_{i<j}w(a,b)(a+b)^3=75 .
$$
Here the two elementary sums over $C$ are $-(a+b)$ and $a^2+ab+b^2$. In $w(a,b)(a+b)^3$ the only terms with both exponents divisible by five are $-3a^5-3b^5$, and the unordered sum is half the ordered sum.

Consequently
$$
 \sqrt{150}F|\psi\rangle=-25\eta(xv-yu)^3 .
$$
Each of the four monomials in the binomial expansion contributes $36$ to the squared norm. The resulting probability is therefore $600\eta^2(1-\eta)/5^5$. The same calculation for identical H photons gives $x\prod_{j=0}^4(sx+z^jy)=s^5x^6+xy^5$, hence baseline probability $(120+720\eta^5)(1-\eta)/5^5$.

## Ratio and eigenvalue

For $0\le\eta<1$ the ratio is $5\eta^2/(1+6\eta^5)$. Its derivative has the sign of $1-9\eta^5$ in the interior. The maximizing $\eta=9^{-1/5}$ gives $3/9^{2/5}=3^{1/5}$. Its fifth power is $3$, whereas the fifth power of the Eq. (72) value $2/24^{1/5}$ is $4/3$. This comparison requires no assumption about the unrestricted global maximum.

One can also check the eigenvector identity directly. Put $D=xv-yu$ and write the spatial columns as $h_A=(1,0)^T$, $h_j=(s,z^j)^T$. Applying $(\partial_x\partial_v-\partial_y\partial_u)^3$ to $P_{ij}$ gives
$$
 \langle D^3,P_{ij}\rangle
 =3!\operatorname{per}[\det(h_k,h_l)]_{k\notin J_{ij},\ l\in J_{ij}} .
$$
Each of the $3!$ matchings of H and V photons occurs in $3!$ orders. On removing $s^2$ from the permanent its rows indexed by $c\in C$ are $(-c,a-c,b-c)$. Expansion using the sums above gives
$$
 8(a+b)^3-12ab(a+b)=-4\overline{w(a,b)} .
$$
The last step follows by summing the five powers of $b/a\ne1$. The complement flips the sign. Since the map preserves polarization counts, $F^*D^3=-24\eta\sqrt{150}\,|\psi\rangle$ and $F^*F|\psi\rangle=600\eta^2|\psi\rangle$. Restoring the common optical probability factor gives the corresponding eigenvalue for the physical acceptance operator.

The standalone standard-library script *fock6.py* independently expands every accepted path over the exact fifth cyclotomic ring and checks the state norm, output polynomial, baseline and strict comparison.
