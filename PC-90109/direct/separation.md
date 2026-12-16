# Strict separation from the two-V sector at every size from six photons

For the Fourier ring with $q$ sites and one auxiliary input, let $n=q+1$. Assume the proved spectrum formula, writing $a_{k,r}t^k/(1+nt^q)$ for a nonconstant normalized branch. In the sector with exactly two V photons, only $r=0,1,2$ are available by the decomposition of the two-subset space. For every $q\ge5$ the global maximum over transmittances and arbitrary internal states **strictly exceeds** the maximum in this whole sector. Consequently the state family in [Pioge, Cerf and Novo, Eq. (58)](https://arxiv.org/pdf/2612.04308v1#page=11) cannot attain that global maximum at any of these sizes.

For fixed $k$ the coefficients strictly increase with $r$. For $1\le k\le j=\lfloor(q-1)/2\rfloor$ the best branch has $r=k+1$ and peak
$$
 B_k=(k+1)\left(\frac{k}{n(q-k)}\right)^{k/q}.
$$
We have $B_2>B_1>1$. Indeed
$$
 (B_2/B_1)^q=(3/2)^q\frac{4(q-1)}{(q+1)(q-2)^2}>1,\qquad B_1^q=\frac{2^q}{q^2-1}>1.
$$
Here $(q+1)(q-2)^2<q^2(q-1)$, while $(3/2)^q>q^2/4$ and $2^q>q^2$ follow by induction from $q=5$, since $(1+1/q)^2\le36/25<3/2$.

For $k>j$, all $a_{k,r}\le n$. Thus the peaks are at most $\sqrt n/2$ by $nt^{q/2}/(1+nt^q)\le\sqrt n/2$ on $0\le t<1$. For odd $q$,
$$
 2q\log(2B_j/\sqrt n)=\log n-(q-1)\log(1+2/(q-1))>\log n-2 .
$$
For even $q$,
$$
 q\log(2B_j/\sqrt n)=\log n-q\log(1+1/q)
 -\tfrac{q-2}{2}\log(1+4/(q-2))>\log n-3.
$$
Both lower bounds are positive for $q\ge20$. For $5\le q\le19$, [fock_gram.py](fock_gram.py) verifies $B_j$ exceeds every peak with $k>j$ directly by comparing the rational numbers
$$
 \left(a_{k,r}(q-k)/q\right)^q\left(\frac{k}{n(q-k)}\right)^k.
$$
The constant symmetric ratio and the branch $1/(1+nt^q)$ are at most one. Every global maximizer among branches therefore has $2\le k\le j$ and $r=k+1\ge3$. There are finitely many branches at each size, which gives the strict gap. The comparison concerns optimized ratios. It does not assert a strict gap at every fixed setting, or any enhancement by product inputs.

