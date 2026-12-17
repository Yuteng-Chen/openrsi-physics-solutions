# A monic obstruction from the largest powers

We strengthen the [uniform theorem](all-ranges.md) by showing that a remaining counterexample would also require $z$ itself to be an algebraic integer. Thus it must be an **algebraic unit**, since its reciprocal is an algebraic integer. Together with the positive-axis exclusion this rules out all rational activities in the question. We use $j=m-5\ge1$ for the number of block steps. Only the four letters $E,J,F_1,F_2$ are needed at the starting level.

## Interpreting the word expansion

For the word families below, the scalar $p(w)$ counts binary arrays with a factor $z$ for every occupied site. The following description includes fixed occupied sites in the count. A word has length $L$ on expanding $E,J$ to one position each, and $F_k$ to $k+1$ positions. Start with rows $t=-1,0$ of length $L$, partitioned into these same blocks.

| Letter | Row $-1$ | Row $0$ |
|---|---|---|
| $E$ | 0 | 1 |
| $J$ | 0 | 0 |
| $F_k$ | $1^k0$ | $0^k*$ |

Each star is independently zero or one. Subsequent rows $1\le t\le j-1$ have length $L+t$. At column $i$ a one in row $t$ is allowed precisely when both $(i,t-1)$ and $(i-1,t-2)$ are zero, with missing entries read as zero. There is no horizontal exclusion along a row in this representation.

To verify the interpretation, the word transition in the uniform proof records the current row as the next previous row. A run of $i$ ones followed by zero emits $F_i$, so its ones are charged at the next transition or final evaluation. Their positions in the next row are forced zero. An isolated zero emits $F_0=J+E$, leaving a free bit, except for the additional constraints below. At the right edge the appended zero terminates any pending run.

More explicitly, a block $F_k$ begins with a zero of the current row. This closes the pending run. Its next $k-1$ zeros emit $J$ rather than free bits, due to the previous row's ones one position to their left. Its final star emits another forced $J$ if zero, and otherwise begins or continues the run of current ones with index one. This is exactly the two-branch rule with factor $z^k$. Thus the previous row forbids precisely the shifted positions specified above, in addition to the vertical exclusions. The terminal character counts the ones in the last previous row while setting its current row to all zero. Equivalently row $j$ is empty, with no further cost or restriction. This proves the interpretation, including when $j=1$.

## Leading coefficients

Choose the prefix $X$ to be empty for even $j$ and $E$ for odd $j$. Put
$$
a=p(XF_1),\quad b=p(XF_2),\quad c=p(XF_1 F_1).
$$
In all three arrays the columns after the stated blocks have lengths $j-1,j-2,\ldots,1$, starting at rows $1,2,\ldots,j-1$. Denote the sum of the ceilings of half these lengths by $d$. This is an upper bound on their total occupation from the vertical exclusions alone. The prefix contributes at most zero for even $j$ and $(j+1)/2$ for odd $j$. Let $b_0$ be $d$ plus this prefix bound.

For $j=2h$, a block $F_1$ contributes at most $1+h+h=j+1$. At equality its first column has the fixed one at $-1$ and must occupy rows $1,3,\ldots,2h-1$, the unique maximum on an odd path. The shifted exclusion then forces the second column to use rows $0,2,\ldots,2h-2$ for equality. This choice allows the next block to repeat the pattern.

For $j=2h+1$, equality in the prefix column requires occupation at $0,2,\ldots,2h$. The first column of the next $F_1$ has a fixed one at $-1$, zero at zero, and all later even rows are forbidden by the preceding column. For equality it must occupy every positive odd row. The second column must occupy every nonnegative even row. Thus the block contributes at most $1+h+(h+1)=j+1$, with a unique simultaneous maximizer. The bound on the first column also follows just from the $2h$ positions after row zero. A second block has the same behavior.

The trailing columns can attain their bounds uniquely in either case. After the last even-row pattern the first trailing column starts at row one and must take the odd rows. The next starts at row two and must take the even rows, and so on. Indeed the preceding column forbids every other site starting with the second available site. This makes each of $a,c$ monic, of degrees $b_0+j+1$ and $b_0+2(j+1)$ respectively.

For $F_2$ its three columns contribute two fixed ones at $-1$. The first two columns have zeros at row zero and the last two have zeros at row one whenever that row exists. For even $j=2h$ the subsequent contributions in rows zero and later are at most $h,h-1,h$, using only the vertical constraints and these fixed zeros. For odd $j=2h+1$ they are at most $h,h,h+1$. Consequently
$$
\deg b\le b_0+3h+1\quad(j=2h),\qquad
\deg b\le b_0+3h+3\quad(j=2h+1).
$$

## Conclusion

Prepending $X$ to both matrix identities for $F_2$ and $F_1^2$ gives $b=(z+2)\mu a$ and $zc=-(2z^2+4z+1)\mu^2 a$. Hence a counterexample requires
$$
(2z^2+4z+1)b^2+z(z+2)^2 ca=0.
$$
The second summand is monic of degree $2b_0+3(j+1)+3$. The bound for the first summand is strictly smaller for both parities. Thus the displayed polynomial is monic with integer coefficients, proving the claim. There is no division by any evaluated word polynomial. This argument leaves possible nonrational algebraic units without a positive real conjugate unresolved.
