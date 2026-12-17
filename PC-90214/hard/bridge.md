# From an arbitrary charge to one path vector

This is a necessary condition. We use the [original word calculus](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/reduction.md) of Zhang and Cui on sufficiently large cycles. All transposes are ordinary. The symbols $Z,J,R$ without indices refer to cycles. With a subscript they refer to the indicated path. Write $B(Q)=Z^{-1}QZ$. Scalars can be dropped.

## Two symmetries and leading words

Let $r\ge9$ be the largest length of a nonzero canonical coefficient. The involution $Q'=(RQR^{-1})^t$ preserves commutation, since $T'=T$. At least one of $(Q\pm Q')/2$ has a nonzero length-$r$ term. Work with that part, so $Q'=\epsilon Q$, $\epsilon=\pm1$. Then
$$
H=B(Q)=\epsilon J H^t J.
$$
By [the boundary argument](../hard2/boundary.md), $H$ has width at most $r$. We only need that upper bound. Both $Q$ and $\widetilde H=JHJ$ have width at most $r$, and their $B$ images have width at most $r$, since $B(\widetilde H)=JQJ$. In each input the length-$r$ DD endpoints vanish by the triangular two-sided expansion argument. The weighted transpose symmetry removes UU as well. For $\widetilde H$ this symmetry has parameter $-1$, as $J\widetilde H^t J=\epsilon\widetilde H$. The mixed recursion in the boundary note only needs the width bounds and the absence of DD, so it applies to both inputs.

The length-$r$ coefficients with opposite flips at the ends are determined by the two families $UD\,w\,UD$ and $DU\,w\,DU$. Indeed the inward neighbor of U is I or D. The recursion replaces I by D, possibly also changing the preceding X to I. Transposition and reflection give the corresponding recursion at the end D. The two operations on opposite ends use disjoint sites here.

## Interior matrices

Set $m=r-5$. Write $W_j$ for independent binary strings on a path of length $j$. Use the actual tensor matrix of the interior word in the indicated row and column coordinates, summing with the canonical coefficients. Each such conversion is invertible. For fixed directed row and column differences, the allowed common occupied sets form a down-set and the conversion is its containment matrix. Exterior letters fix the forbidden boundary bits on each index.

* For $Q[UD\,w\,UD]$, $|w|=m+1$, use row $a0$, column $0b$, with $a,b\in W_m$. Call the resulting matrix $C$. For $Q[DU\,w\,DU]$ use row $0a$, column $b0$, giving $C'=\epsilon R_m^{-1}C^t R_m$. The exterior contributes zero net degree.
* For $H[DU\,w\,DU]$ use the second convention, giving $D_*$, and for $H[UD\,w\,UD]$ the first, giving $D_*'=\epsilon J_m D_*^t J_m$.
* For $N=Q[UD\,p\,D]$, $M=Q[D\,p\,DU]$, $K=Q[D\,p\,D]$, $|p|=m+2$, use row $x\in W_{m+2}$, column $0b0$, $b\in W_m$. Here $K$ belongs to length $r-1$.

Define insertions
$$
J_R(t)e_a=-t e_{a00}+e_{a01},\qquad J_L(t)e_a=-t e_{00a}+e_{10a}.
$$
The mixed recursions give
$$
N=J_R(z) C,\qquad M=J_L(z) C'.
$$
For clarity, in $N$ the term $p=wU$ has coefficient $c_w=Q[UD\,w\,UD]$. Transposing the right recursion with the activity weight gives the other terms by adding $-z c_w$ at $p=wI$ and, if $w$ ends in I, $+z c_w$ at $p=(w\text{ with last I changed to X})I$. Discard invalid words. The factor $z$ comes from replacing one U with I or X. With $wU$ the last row bit of $w$ is fixed to zero. With $wI$ the final site of $p$ has column zero and therefore row zero. A spectator may now occupy the last site of $w$ in both indices. The X correction removes exactly those entries, including the case where no such spectator is allowed. This proves the first matrix identity. Reflection proves the second. Applying these identities to $\widetilde H$ with parameter $-1$ and removing the parity signs gives
$$
H[D\,p\,DU]=J_L(1)D_*,\qquad H[UD\,p\,D]=J_R(1)D_*'.
$$
Indeed $-J_{m+2}J_R(-1)J_m=J_R(1)$ and likewise on the left. The extra minus is the parity of the three exterior flips.

## Comparing two fixed D sites

When two designated D sites survive the transformation, the action on the interior is
$$
B_0(A)=Z_{m+2}^{-1} A Z_m.
$$
In the local basis only the letter D has a nonzero entry at row zero and column one. Fixing those bits therefore extracts exactly the surviving D letters. The designated D positions have original and final row zero and column one. Intermediate rows on the left are subsets of the final row, hence zero there. Intermediate columns on the right contain the final column and have both neighboring bits forced to zero. Subset summation on the interior is thus unrestricted for the row and restricted to the central $m$ sites for the column. Equivalently use the replacement table with both D letters retained. The down-set conversion above includes all spectators.

A D in the output can come only from a D. With the two designated sites separated by $p$, the length bound allows at most one additional input site outside them. Such a site, if present, must be U since D and X are forbidden next to D. The added U from an exterior identity has coefficient $-1$. This exhausts the possibilities, yielding
$$
0=H[UD\,p\,DU]=B_0(K-M-N),\qquad
H[D\,p\,DU]=B_0(M-K),\qquad H[UD\,p\,D]=B_0(N-K).
$$
The first equality uses length $r+1$. Substitution gives
$$
J_L(1)D_*=-Z_{m+2}^{-1}J_R(z)C Z_m,\qquad
J_R(1)D_*'=-Z_{m+2}^{-1}J_L(z)C' Z_m.
$$

## Necessity of a vector pencil

Taking row spaces in the second equation and transposing gives
$\operatorname{im}D_*=J_m Z_m^t R_m\operatorname{im}C$, since the left factors are injective. Write $V=\operatorname{im}C$. The first equation implies
$$
J_R(z)V=Z_{m+2}J_L(1)J_m Z_m^t R_m V.
$$
If $V\ne0$, these two injections of $V$ onto the same image differ by an invertible endomorphism of $V$. Over $\mathbb C$ it has an eigenvector $a\ne0$ with eigenvalue $\lambda\ne0$. Consequently
$$
J_R(z)a=\lambda Z_{m+2}J_L(1)J_m Z_m^t R_m a=-\lambda S_m a,
$$
in the notation of [the terminal test](end.md). This uses only necessity and makes no claim that every pencil solution lifts to a charge.

If the pencil has no such vector, $C=0$, and the first equation forces $D_*=0$. The transposed families vanish too. By recursion every opposite-flip leading pair vanishes for both $Q$ and $H$. The [one-sided lemma and mixed difference](../hard2/close.md) now eliminate the remaining leading terms, contradicting the choice of $r$.
