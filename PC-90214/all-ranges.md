# A uniform exclusion theorem and two polynomial obstructions

## Theorem on the positive axis and reciprocal integers

Consider the [hard-square question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211) of Zhang and Cui. For **every finite range**, a nonscalar eventual charge at a nonzero activity other than $-1$ would require $1/z$ to be an algebraic integer and $z$ to have no positive real conjugate (including itself). In particular there is no such charge at any positive real activity or any transcendental complex activity. For rational $z$ the remaining candidates have the form $-1/b$ with integer $b\ge2$.

The [leading-degree argument](units.md) further excludes all these remaining rational candidates. We prove necessary conditions, without asserting any exceptional charge exists. The argument does not bound the range. The [original base cases](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/finite.md) cover lengths through eight. For longer lengths use [the word and interior reductions](hard/bridge.md) and the beginning of [the terminal note](hard/end.md). The larger finite computation is independent of the following argument.

## 1. From the vector equation to a pair of functions

On the independent words $W_m$ of a path let $t=T_m a$, with $T_m[x,y]=[x\cap y=\varnothing]z^{|y|}$. Invalid words have value zero. Here $m=r-5\ge4$ for the actual maximal canonical length $r$. The necessary vector equation for nonzero $a$ is
$$
[x_1=0]t(x_{3:m+2})=\mu (U_m a)(x),\qquad \mu=-1/\lambda\ne0,
$$
with $U_m a$ having suffix slices $00,01,10$ equal to $-za,a,0$. Indices are one-based and inclusive. The equation on $p01$ gives $\mu a(p)=[p_1=0]t(p_{3:m}01)$. In particular $a$ vanishes on initial bit one.

For the block argument below take $m\ge6$. For $m=4,5$ use [the finite tests](hard/end.md) at just these two sizes. Write $n=m-2$, $l=n-2$, $f(x)=a(0x0)$ on $W_n$, and $h(v)=a(0v01)$ on $W_{n-1}$. These account for all possible nonzero entries. Set
$$
b(v)=f(v0)+zf(v1),\quad d(w)=b(w0),\quad e(w)=b(w1),\quad g=d+ze
$$
for $w\in W_l$. The two terminal relations derived in [the independent check](NEWTON.md) give
$$
h=-(1+z)b/z,\qquad f(w00)+zf(w10)+(1+z)f(w01)=0.
$$
Indeed the first relation is its $F_1$ at prefix $0v$ and the second is $F_2$ at $0w$. Hence $f(w10)=e(w)$, $f(w01)=-g(w)$ and $f(w00)=d(w)+zg(w)$. Thus the two-column matrix $G=[g\ e]$ is nonzero.

For $k\ge1$ put
$$
L_k[x,y]=z^{|y|}\prod_{i=1}^{k-2}(1-x_{i+2}y_i),\qquad M_k=P_k L_k Q_k.
$$
Here $P_k$ and $Q_k$ retain last bit zero and penultimate bit zero, respectively, $Q_1=I$, and empty products equal one. The equation on suffix $01$ gives
$$
L_n f=\mu f,\qquad L_l d=\beta d,\qquad M_l d=\beta e,\quad \beta=-\mu(1+z)/z.
$$
For the first equality evaluate $t(x_{2:n}001)$. Its final bit forces the last input bit zero. For the others evaluate $\mu h(v)=t(v_{2:n-1}0101)$. The input has form $0u0$ with $u_{n-1}=0$. After summing the last bit of $u$, the remaining weight is $d$ times the ordinary path weight. For $v=w0$ this gives $L_l d$. For $v=w1$ the extra disjointness condition forces the penultimate bit of the length-$l$ input to vanish, and $w$ must end in zero, giving $M_l d$. Now substitute the formula for $h$.

Evaluating the first equality at $w00,w10,w01$ gives, respectively,
$$
L_l g=\mu[(1+z)g-ze],\quad M_l g=\mu e,\quad L_l P_l g=-\mu g.
$$
Indeed the weighted sum over the last two input bits is $d+ze$, and the output bits $10$ or $01$ impose the indicated further zero. Since $P_l e=e$, substitution yields
$$
L_l G=G A,\qquad M_l G=G B,\qquad L_l P_l G=G C,
$$
where the starting matrices include the factor $\mu$. With $q=(1+z)^2/z^2$ and $s=(1+2z)/z^2$ they are
$$
A=\mu\begin{pmatrix}1+z&q\\-z&z(1-q)\end{pmatrix},\quad
B=\mu\begin{pmatrix}0&0\\1&s\end{pmatrix},\quad
C=\mu\begin{pmatrix}-1&q\\0&z(1-q)\end{pmatrix}.
$$
None of these steps assumes that the two columns are independent.

## 2. Removing a site

At any width $k\ge2$ suppose these three intertwining equations hold, with subscript $k$ in place of $l$. Define $D=A-C$, $E=A-B$, $J=C-E$ (this local $J$ is unrelated to the parity matrix in the word argument). Slice $G$ by the last bit, zero-padding the slice ending in one, and set $G'=[G_0\ G_1]$ on $W_{k-1}$. Write
$$
R=[C\ \ D/z],\qquad S=[J\ \ D/z].
$$
The three identities at width $k-1$ hold with
$$
A'=\begin{pmatrix}R\\0\end{pmatrix},\qquad B'=\begin{pmatrix}0\\R\end{pmatrix},\qquad C'=\begin{pmatrix}S\\0\end{pmatrix}.
$$
In fact for any input $x$ with slices $x_0,x_1$, the output slices of $L_k x$ are $L_{k-1}(x_0+zx_1)$ and $M_{k-1}(x_0+zx_1)$. Those of $L_kP_k x$ replace the argument by $x_0$. Those of $M_k x$ are $L_{k-1}P_{k-1}(x_0+zx_1)$ and zero. The last equality uses $P_{k-1}x_1=x_1$. Subtracting gives the asserted blocks. The operation preserves nonzeroness of $G$.

After $j=l-1=m-5$ steps the width is one. Use subscripts $0,\ldots,j$ on the triples to count steps, and $S_i$ for the block row used to pass from $i-1$ to $i$. At width one,
$$
L_1=\begin{pmatrix}1&z\\1&z\end{pmatrix},\quad
M_1=\begin{pmatrix}1&z\\0&0\end{pmatrix},\quad
L_1 P_1=\begin{pmatrix}1&0\\1&0\end{pmatrix}.
$$
The first row $\phi$ of the last $G$ cannot vanish, since then $L_1 G=GA_j$ would force the second row zero as well. Write $F_i=D^i C$ for the letters of a word at any one level, with $F_0=C=J+E$. The subscript on a letter $F_i$ denotes its exponent, not its level. At the terminal level,
$$
\phi E=0,\qquad \phi J=\phi,\qquad \phi F_i=z^i\phi.
$$
This follows from the first rows above and $\phi D=z G(1)$, $G(1)D=zG(1)$, $G(1)C=\phi$.

## 3. A word evaluation with nonnegative integer coefficients

Take a word $w$ in $E,J,F_k$ ($k\ge1$), allowing $F_0$ as shorthand. At one transition let $[u\ v]$ be any row on the primed space, and set $V_i=uE^i$. Direct block multiplication gives
$$
V_i S=[u\ v]F'_i,\qquad
V_i E=V_{i+1},\qquad V_i J=\operatorname{first}([u\ v]F'_i).
$$
Here $\operatorname{first}$ returns the first block of a row. For $k\ge1$,
$$
V_i F_k=z^k\big(\operatorname{first}([u\ v]F'_i(J')^k)+
\operatorname{first}([u\ v]F'_i(J')^{k-1})E\big).
$$
Indeed $D'=\left(\begin{smallmatrix}E&0\\0&0\end{smallmatrix}\right)$, so the first identity is immediate. For an arbitrary row $[a\ b]$ the second block of $[a\ b]J'$ is $bD/z$, and the first block of $[a\ b]E'$ is $(a-b)C$. Apply these facts to $[a\ b]=[u\ v]F'_i$ to obtain the last display.

Consequently $u w S$ can always be written as $[u\ v]$ times a sum of primed words. Start an index $i$ at zero. Process letters from left to right.

* $E$ increases $i$ by one.
* $J$ emits $F'_i$ and resets $i$ to zero.
* $F_k$ for $k\ge1$ multiplies by $z^k$ and emits $F'_i(J')^k$ with index reset to zero, plus the branch emitting $F'_i(J')^{k-1}$ with index reset to one.
* At the end append $F'_i$. Expand $F_0$ as $J+E$ when processing it.

At each level use the all-zero row of the corresponding $G$ as the row before any word. Its first block at the next level equals the preceding row. The transition is valid for arbitrary rows, so it can be applied to each emitted word. After all steps evaluate using the terminal row identities. This defines polynomials $p(w)\in\mathbb Z_{\ge0}[z]$ satisfying
$$
G_{\rm start}(0^l)\, w(A_0,B_0,C_0) S_1\cdots S_j=p(w)\phi.
$$
In particular every matrix identity at level zero gives the corresponding scalar identity because $\phi\ne0$. The polynomials depend on the number of steps. They are defined without assuming that a charge exists.

For any number of steps a word using only $J,E,F_0$ has constant term one if it has no $E$ and zero otherwise. For zero steps this follows from terminal evaluation. For a positive number, an $E$ creates a positive index which must eventually be emitted, producing a factor of $z$ at the next step or at terminal evaluation. Expanding all $F_0$ as $J+E$, the sole surviving constant branch chooses $J$ everywhere. In particular, writing $1$ for the empty word,
$$
p(1),p(J),p(J^2),\quad U=p(F_1)/z,\quad V=p(F_2)/z^2,\quad W=p(F_1^2)/z^2
$$
are all polynomials with nonnegative integer coefficients and constant term one. For the last three this follows by removing the indicated powers at the first transition. Only the branch resetting to zero at each $F_k$ can contribute a constant, since every other branch leaves a positive index to be emitted. The same assertion holds at zero steps.

## 4. Two obstructions

At level zero direct multiplication gives
$$
F_2=(z+2)\mu F_1,\qquad F_1^2=-\frac{2z^2+4z+1}{z}\mu^2 F_1 .
$$
Thus $zV=(z+2)\mu U$ and $z^2W=-(2z^2+4z+1)\mu^2 U$. Eliminating $\mu$ by multiplication, using $z\ne0$, gives
$$
\boxed{(z+2)^2 U W+(2z^2+4z+1)V^2=0.}
$$
The left side has nonnegative integer coefficients and constant term five. It cannot vanish at a positive real number. Its algebraic roots have no positive real conjugate.

The characteristic identity for $J$ gives
$$
z^2 p(J^2)-(1-z)(z^2+3z+1)\mu p(J)-(z+2)(2z+1)\mu^2 p(1)=0.
$$
Multiplying by $(z+2)U^2$, using $zV=(z+2)\mu U$, and cancelling only $z$ gives
$$
\boxed{z(z+2)U^2 p(J^2)-(1-z)(z^2+3z+1)UVp(J)-z(2z+1)V^2 p(1)=0.}
$$
The constant term is $-1$. Reversing the coefficients and changing sign gives a monic integer polynomial for $1/z$. Neither elimination divides by $U$, $V$ or $z+2$. These identities prove the theorem. They do not prove the two polynomials have no shared complex roots outside the excluded activities.
