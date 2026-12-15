# A 556-term support bound for AME(8,4)

## 1. Result and notation

Let a probability distribution on eight four-letter coordinates be uniform on every four-coordinate marginal. Let $S$ be its positive support.

**Theorem.** Either the distribution is uniform on exactly 512 words, or $|S|\ge556$.

**Quantum corollary.** In every local orthonormal product basis, any absolutely maximally entangled state on eight four-level systems has at least 556 nonzero complex coefficients. The question of existence of such a state remains open. This argument gives no conclusion on tensor rank, or on attainability at 556.

The previously reported 512-or-at-least-544 alternative is due to [Denis Titov, #1025](https://github.com/OpenRSI-Foundation/physics-commons/issues/1025). We strengthen its second branch by twelve. All new exclusions concern the classical marginal problem. The [array obstruction of Bo Chen, #794](https://github.com/OpenRSI-Foundation/physics-commons/issues/794) enters only at the final step for quantum states.

**Outline.** Assume the support excess over 512 is at most 43. We derive strong restrictions on the slices obtained by specifying one letter. The slices with two-symbol projections have complementary boxes that are exactly full. This eliminates every case where each site with three or more symbols of nonintegral weight has such a slice. In the remaining case there are three more expensive slices at one site. Each can be represented using two affine subspaces over the field with two elements. The parity of four-site marginals forces these six subspaces to overlap in a way forbidden by a binary-box bound.

Throughout, $p_x$ denotes probability multiplied by 512. Let $U$ consist of the words with nonintegral $p_x$. A letter specifies a site and one of its symbols. Pairs and triples always involve different sites. A pattern $P$ fixes $s\le4$ letters. A subscript restricts a set to the words extending that pattern. Put
$$
 M(P)=\sum_{x\in U_P}p_x,\qquad v(P)=|U_P|,\qquad e(P)=v(P)-M(P).
$$
Write $M=M(\varnothing)$ and $E=e(\varnothing)$. A pattern is active when $U_P$ is nonempty. An active alphabet at a site means the symbols occurring in $U$, or in a specified slice of $U$ if we are working conditionally. In particular, a site can have a binary active alphabet while still having four symbols in the original law.

## 2. Inputs and moment calculations

We use the following results of [Titov’s pinned proof, §§2–5](https://github.com/DTitovAI/physics-commons-research/blob/9aff21c9753200bcf118837abf4086bfd31639b3/problem-78-gap/proof.md). The moment tests include the two-word inequalities from [#364](https://github.com/OpenRSI-Foundation/physics-commons/issues/364). The finite data and their independent verification are described in [the audit](audit.md).

1. Each weight is at most $7/5$. Two distinct words at Hamming distance one or two have combined weight strictly below two. Each integral atom therefore weighs one, and a four-site bin, which weighs two, contains at least two words.
2. A triple with exactly eight extensions has all weights one. The five pairings obtained by matching equal symbols in each remaining coordinate form a connected nonbipartite graph on its eight extensions.
3. The full mass of any $s$-site pattern is $2\cdot4^{4-s}$. Thus $M,v,e$ are integral and additive under one-site refinement, $e(P)=|S_P|-2\cdot4^{4-s}\ge0$ and $E=|S|-512$. An active pattern on at most three sites has positive excess by item 2 and refinement.
4. For each active $P$, $M(P)\ge2^{4-s}$ and $v(P)\ge2^{5-s}$. One way to see this is to find a smallest set of remaining coordinates with a nonintegral projected $U_P$-mass. Its size $k$ is at least $5-s$. The table has integral line sums, so a nonintegral cell forces another on each line through it. Slicing in one direction and inducting gives at least $2^k$ nonintegral cells. Just one nonempty slice already contains $2^{k-1}$ different patterns on the other $k-1$ sites, each with a positive integral projected mass.
5. Active pairs have excess at least four and active letters at least eight. An active triple of excess one has mass at least four in $U$. We will strengthen that last assertion below.

For a box fixing $s$ symbols and allowing at most two symbols at every remaining site the respective full mass caps for $s=0,1,2,3$ are
$$
 64/5,\quad 8,\quad 4,\quad 16/5.
$$
Six binary restrictions alone have cap $96/5$. If $U$ is nonempty, at least three sites have at least three symbols in $U$. Otherwise the six-binary bound is smaller than the mass of three active letters at any one site. If there are no such sites, the eight-binary bound contradicts $M\ge16$.

For clarity, all caps below apply to the **original** scaled distribution. They bound the mass of any subset of the box by positivity. A fixed pattern on $s$ sites leaves a $(4-s)$-wise uniform distribution on the other sites after normalization. In particular if $X,Y$ count hits on $b$ binary and $t$ ternary restrictions at disjoint remaining sites, then for $i+j\le4-s$ the full integral on the fixed slice is
$$
 \int\binom Xi\binom Yj\,dp
 =2\cdot4^{4-s}\binom bi\binom tj\,2^{-i}(3/4)^j.
$$
All smaller alphabets can be enlarged to the sizes specified.

We need a cap for seven binary sites and one ternary site. With $X,Y$ as above and no fixed symbols, use
$$
 \frac{30-20Y+X(-24+14Y)+\binom X2(18-8Y)+\binom X3(-12+3Y)+6\binom X4}{45}.
$$
It majorizes the all-hit indicator on $0\le X\le7$, $0\le Y\le1$ and integrates to $208/15$. With two fixed symbols and $b=0,1$ binary sites and $6-b$ ternary sites, put $K=X+Y$. The majorant $(K-3)(K-4)/6$ gives caps 10 and 8 respectively. The same quadratic with denominator 12 and the shifted roots 2 and 3, i.e. $(K-2)(K-3)/12$, gives the two-fixed all-binary cap four. Precise finite checks accompany the proof.

Assume from now on $U\ne\varnothing$ and $E\le43$. We will reach a contradiction.

## 3. A matching of narrow letters

An active letter is **narrow** if its slice in $U$ uses at most two symbols at each other site. Otherwise call it **broad**. A narrow letter has mass exactly eight by the one-fixed binary cap and the projection bound. Conversely a mass of eight permits at most two active continuations at every site since each active pair weighs at least four. For a narrow letter both continuations at each other site occur, with mass four each by the two-fixed binary cap. Given one continuation, both choices still occur at every third site, each with mass two. Indeed, a single choice would put mass four in a three-fixed binary box of cap $16/5$. The two lower bounds of two then force equality. A broad letter has mass at least 12 and excess at least 12 since it has at least three continuations at some site.

Join two narrow letters at distinct sites if they occur together in $U$. Every vertex has degree at most one:

1. Suppose $a$ meets narrow $b,c$ at two different sites. Then $abc$ occurs with mass two. The three corresponding slices lie in a single eight-binary box. At any other site two intersecting slices have identical binary alphabets since their intersection uses both symbols. At a site of one selected letter, the other two slices agree there and include that selected letter. Their union therefore has mass $3\cdot8-3\cdot4+2=14$, greater than $64/5$.
2. Suppose $a$ meets two narrow letters $b,c$ at the same site. The disjoint slices for $b,c$ use identical binary alphabets on the other six sites, by intersecting each with $a$. At the site of $a$ their two alphabets both contain $a$ and their union has size at most three. At the site of $b,c$ only two symbols occur. Their total mass 16 exceeds the mixed cap $208/15$ on a box of seven binary restrictions and one ternary restriction.

## 4. Excluding masses 12 and 13 on a letter

Fix an active letter $a$ with $M(a)=12$. A site elsewhere sees at most three symbols since every active pair has mass at least four. At least one site sees three by the one-fixed binary cap. At any such site $B$ each pair $ab$ has mass four. It has exactly two continuations at every third site: each continuation weighs at least two, and if one were constant the three-fixed binary cap would be $16/5<4$. Thus each continuation weighs two. Summing these masses over $b$, the possible multiplicities at any other site are $(2,2,2)$ or $(3,3)$ because a positive pair must weigh at least four. Consequently all other sites use either three symbols (called regular) or two (binary). Let $r$ count the regular sites and $q=7-r$. If $r\le2$, at least five sites are binary. With $X$ the number of hits on five such sites, $(X-2\binom X2+3\binom X3)/15$ majorizes the all-hit indicator and integrates to $32/3<12$ on the fixed slice. Thus $r\ge3$.

On any two regular sites the six active pairs have mass two in the $a$ slice. Each symbol is paired with two of the three symbols at the other site. Thus the three unused pairs form a permutation. On fixing one regular symbol, at two further regular sites the $2\times2$ table has both row and column sums two. At least one entry is forbidden by the unused permutation between those two sites. This forces a permutation times two. Hence any two regular symbols occurring together determine all regular symbols. There are six regular words, each with mass two, and each symbol occurs in exactly two of these words. Distinct words share at most one position. The $r$ partitions of six words into three pairs are therefore edge disjoint, implying $3r\le15$.

Consider the entire slice fixing $a$, including the integral words. For a word of that slice let $n,h$ count membership among the regular and binary symbols used in $U_a$. Make a graph on the $n$ regular hits, joining two hits if their symbols occur together in one of the six regular words. Write $e$ for its edge count and $w=\sum_v\binom{d_v}{2}$.

For every positive word of the fixed-$a$ slice outside $U_a$ the following hold.

1. No three regular hits match a common regular word. Its entire mass two would already fill that four-site bin, fixing $a$ and the three matches. Thus each of the $n$ hits belongs to exactly two of the six regular words, each regular word represents at most two hits, and two hits share at most one word. It follows that $d_v\le2$ and $2n-e\le6$.
2. For each regular hit $b$, the four units of $U_{ab}$ fill a six-binary box in that fixed pair. The two-fixed cap $4$ uses the polynomial $(K-2)(K-3)/12$ on the number of hits $K$ in that box. Equality forces any exterior word containing $ab$ to have $K\in\{2,3\}$. Every binary site gives the same two allowed symbols throughout the $a$ slice, and regular sites hit precisely along graph edges from $b$. Therefore $d_b+h\in\{2,3\}$.
3. For $r=5$, all exterior words with $n=0$ agree on $a$ and the five unique excluded regular symbols. Their mutual distance is at most two. Since each weighs one, the prior two-word bound permits at most one such word.

Use the ordered list of features
$$
1,h,\binom h2,\binom h3,n,nh,n\binom h2,\binom n2,h\binom n2,\binom n3,e,en,eh,w,[n=0].
$$
Every feature except the last depends polynomially on at most three of the seven remaining coordinates per monomial. Integrate against the three-wise uniform slice of mass 128. For $\binom ni\binom hj$ the integral is $128\binom ri\binom qj(3/4)^i(1/2)^j$. The integrals of $e,en,eh,w$ are, respectively,
$$
48\binom r2,\quad12\binom r2(8+3(r-2)),\quad24q\binom r2,\quad24r\binom{r-1}2.
$$
Indeed, a specified pair gives an edge with probability $6/16$, and two edges with a common specified centre occur with probability $(3/4)(2/4)^2$. Use the last feature only for $r=5$, where its integral is at most one.

For each $r$, take the following coefficients against the feature list.

| $r$ | Coefficients | Upper bound on full integral | Contribution in $U_a$ |
|---|---|---:|---:|
|3|0,1,−1,1,−1,0,0,1,0,0,2,−1,0,1,0|20|24|
|4|0,12,−12,5,−5,−4,4,6,0,−3,0,0,0,0,0|104|108|
|5|−10,0,6,0,6,0,−2,−3,0,1,1,0,0,−1,10|−298|−288|

The restricted contribution follows by taking $n=r,h=q$ and the complete graph. The exterior contribution is nonnegative, as is checked for every labelled graph satisfying 1 and 2 and every binary hit count in [check_mass12.py](check_mass12.py). All three upper bounds contradict the corresponding restricted contributions. This excludes $M(a)=12$.

A mass of 13 is also impossible. An active pair of mass five could have at most two symbols per further site and would violate the two-fixed binary cap four. A letter of mass 13 must have a partner site with at least three continuations and can only split $4+4+5$ there.

## 5. A pair with few excess units

Suppose a fixed active pair $P$ has at least four of its six remaining sites using at most three symbols each in $U_P$. Then

$$
e(P)\le5\quad\Longrightarrow\quad M(P)=4.
$$

First, any active triple of excess one has mass at least five. [Titov #1025 §4](https://github.com/DTitovAI/physics-commons-research/blob/9aff21c9753200bcf118837abf4086bfd31639b3/problem-78-gap/proof.md) gives at least four. At mass four there would be five nonintegral words. No symbol occurs just once in any further column since each four-site restricted mass is integral. Thus each remaining site uses at most two symbols, violating the three-fixed binary cap $16/5$.

Fix $P$ and write $m=M(P)$. With $K$ counting hits on four ternary restrictions, the majorant $(K-2)(K-3)/2$ integrates to 12 under the two-fixed slice of mass 32. Thus $m\le12$. A column with four active symbols would have to split at most five excess units among four positive children, requiring mass at least $5+5+5+2=17$. Hence **all six** sites use at most three symbols in $U_P$.

Assume $m>4$. Some remaining site must use three symbols by the two-fixed binary cap. Also $m\le10$ by the six-ternary bound. On any site with three symbols a split of $1+1+2$ or $1+1+3$ requires mass at least $5+5+2=12$. Only $1+2+2$ is possible. It requires $m\ge9$, so no site can use only one or two symbols, since one binary and five ternary restrictions give cap eight. For these last two bounds use $(K-3)(K-4)/6$ on the number of hits on six sites with the prescribed alphabet sizes.

At each of the six sites mark its one symbol whose triple has excess one. Let $L$ count the marked symbols of a word, and let $S$ be its integral over $U_P$. Then $S\ge6\cdot5=30$. Every pair of marked symbols has restricted mass at most two, by the four-coordinate marginal. Thus

$$
S^2\le m\int_{U_P}L^2\,dp\le m(S+60)\le10(S+60).
$$

Here $p$ is the scaled measure. The quadratic inequality forces $S\le30$, hence equality throughout. In particular $m=10$ and every word of $U_P$ has $L=3$. Each of the six selected triples has mass five and excess one, hence contains six words. Counting marked occurrences without weights yields $6\cdot6=36$ on one hand and $3v(P)=3(10+5)=45$ on the other. This contradiction proves the pair claim.

First, every broad letter has excess at least 14, **regardless of the global alphabets**. Indeed if its excess were at most 13, every other site would have at most three continuations inside this letter, since an active pair costs at least four. In particular the hypothesis of the small-excess pair lemma holds inside this letter. A site with three continuations would split the excess into three parts each between four and five. The corresponding three masses must then all be four, giving letter mass 12, already excluded.

## 6. Complementary boxes

For a narrow letter $a$, write $B_i(a)$ for its two allowed symbols in $U_a$ at each other site $i$. Count hits $K$ in these seven alphabets, on the entire slice fixing $a$. The one-fixed binary cap uses the majorant
$$
 H(K)=K(K-3)(K-4)/84.
$$
Its integral is eight, already attained on $U_a$. Hence the full slice has exactly $U_a$ at $K=7$ and only $K=0,3,4$ outside. Replacing $K$ by $7-K$ gives the same integral. The corresponding integrand vanishes at $K=7,3,4$, so the complementary box
$$
 W_a=\{x\in S:x\text{ has }a,\ x_i\notin B_i(a)\text{ at all other sites}\}
$$
has mass eight and consists of integral words of weight one. Each complementary symbol in any other coordinate occurs there with mass four. Indeed either of the two corresponding subslices has mass at most four by the two-fixed binary bound. Fixing such a symbol still leaves both complementary choices at every remaining coordinate, by the three-fixed cap $16/5<4$.

Let $a,b$ be narrow letters at distinct sites with $U_a\cap U_b=\varnothing$. Each is complementary for the other. Inside the full slice fixing $ab$, the parts of $W_a$ and $W_b$ are two six-binary boxes of mass four. Write $K'$ for the number of hits on the six alphabets of the second box. Equality in the two-fixed cap from $(K'-2)(K'-3)/12$ forces every word in this full slice to have $K'=2,3,6$. If the two systems of alphabets differ at **at most two** remaining coordinates, each word of the first box has $K'\ge4$, hence $K'=6$. As both choices occur at each of its six coordinates, the alphabets of the two boxes must agree everywhere. In particular their restrictions to $ab$ coincide, as do $B_i(a)$ and $B_i(b)$ off their two sites.

### The case without three broad letters at any site

First suppose no site has three broad letters. Each site with at least three active symbols then has a narrow letter. A four-symbol site has at least three narrow letters since $2\cdot14+2\cdot8>43$. There are at least three sites with at least three symbols. Two four-symbol sites would force the narrow letter at a third site to meet two narrow letters, impossible by the matching property. A single four-symbol site with all four letters narrow is also impossible. If it has three narrow letters, every chosen narrow letter on another site with three symbols must meet one of the three. There can be at most three other such sites by the matching. At least four sites therefore have at most two active symbols each, so four-wise uniformity gives $M\le512/16=32$. The four-symbol site alone requires $3\cdot 8+14=38$ units of mass, a contradiction.

At each of the at least three ternary sites, select a narrow letter. For any two *unlinked* selected letters $a,b$, their binary alphabets off their own two sites can differ only at the sites of their possible selected partners. At every other ternary site each must use both symbols other than the selected letter. At every remaining site there are at most two possibilities globally, both used. The complementary box argument now gives agreement everywhere off the two sites.

There can be no selected edge $aa'$. Take any third selected letter $b$. It is unlinked to both endpoints by the matching. But $B_i(a)$ at the site $i$ of $a'$ contains $a'$, whereas $B_i(b)$ omits it, contradicting the agreement just proved.

Thus on every ternary site the two nonselected symbols are precisely the allowed pair of every other selected slice. On every binary site the same pair is used throughout. Take the global binary box defined by the complements of these pairs. It contains $W_a,W_b,W_c$ for any three selected letters. Each has mass eight, each pair intersection mass four by the common-box result, and the triple intersection has mass at least one since both complementary symbols occur at the third site in the common four-word slice. Their union has mass at least
$$
 3\cdot8-3\cdot4+1=13>64/5.
$$
This violates the eight-binary bound. Thus there must be a site with three broad letters. It cannot have any additional active letter, as $3\cdot14+8>43$.

## 7. Two structure facts for a mass-four pair

Let $P$ be an active pair of mass four. It sees two symbols on each other site, with mass two each, by the three-fixed binary cap and the projection bound. On two of these remaining sites the four cells have integral masses with row and column sums two. Hence the two binary columns agree up to complementation, or the four cells each have mass one. In the latter case every cell has at least two words since all weights in $U$ are nonintegral.

**Nine words are impossible.** Suppose $e(P)=5$, so $v(P)=9$. Each binary column splits the words into groups of four and five by the projection bound. Orient its minority set as the ones. Distinct minority sets have intersection of size two: one cannot be the complement of another, and the mass-one cells require at least two rows each, so the extra row must be in the majority–majority cell.

For three distinct minority sets the intersection size is zero, one or two. Zero gives the XOR table: the third column is the binary sum of the first two. Size two gives two copies of each odd-parity pattern and a single $000$ row. The pair marginals force mass one on each odd-parity pattern and leave zero for that last row, impossible. Thus some triple has intersection size one, since otherwise all columns would depend on the first two and distinguish at most four words.

This triple displays every binary pattern once, with $000$ twice. Its eight pattern masses alternate between $\alpha$ on even parity and $1-\alpha$ on odd parity, by the pair marginals. Some other column distinguishes the two $000$ rows. Its minority contains one of them and three distinct nonzero patterns with exactly two hits in each of the original positions. Up to permuting the positions, these three patterns are $110,101,011$ or $111,110,001$. In either case some position's two hits have the same parity, and together they weigh one. Hence $\alpha=1/2$. The minority has total mass two, leaving weight $1/2$ for its one $000$ row, and zero for the other. This is a contradiction.

**Eight words form an affine three-flat.** If $e(P)=4$, there are eight words. Each column is balanced by count. After identifying columns up to complementation, every pair is uniform by count since all its cells contain at least two words. Some triple displays all eight patterns. Indeed, a triple of distinct column types with pairwise uniform counts has either that table or a parity relation. If each further column satisfied the parity relation with two fixed distinct types, the words could not all be different. Use the three independent bits as coordinates on $\mathbb F_2^3$. Any other column of a distinct type is one on four points whose vector sum is zero by pairwise balance with the three bits. Those four distinct points form an affine plane. Thus all columns are affine functions and the eight words form an affine three-dimensional subspace of the binary cube.

As above, the weights in these three coordinates alternate between $\alpha$ and $1-\alpha$. If at least four different column types occur, a fourth type is the sum of either two or three basis bits, up to complementation. In the first case pairwise balance with the missing bit and in the second case balance of the fourth type itself make the parity unbiased. Then all weights are $1/2$. Even with only three types, one weight $1/2$ forces all eight to equal $1/2$.

### Elimination of the asymmetric table

Let $a$ be broad with $e(a)\le15$. Every other site uses at most three symbols on $U_a$ since active pairs cost at least four. Write $r$ for the number of sites with three symbols, called ternary in this slice, and $7-r$ for the other sites, called binary. Write $M(a)=8+H$ with $H\ge6$. Each binary site has exactly two choices, since a constant site would put mass at least 14 into the two-fixed box with six ternary alphabets, of cap ten. Similarly $H\le10$.

We need two caps. First $r\ge5$. Indeed if $r\le4$, use three binary and four ternary alphabets containing the slice, and write $X,Y$ for their numbers of hits. On the full slice of mass 128, the polynomial
$$
 \frac{X(6-3Y+\binom Y2)+\binom X2(2Y-6)+3\binom X3}{9}
$$
majorizes the all-hit indicator and integrates to $40/3<14$. Second, a box with three fixed symbols and five ternary alphabets has mass at most $16/3$. With $I$ the number of matches on the three fixed sites and $Y$ the five ternary hits, use
$$
 \frac{\binom I2(6-3Y+\binom Y2)+\binom I3(6Y-15)}{18}.
$$
These tests follow by direct evaluation on the integer grids and the usual binomial moment formula.

At each ternary site the three excesses are all at least four, so at most one is greater than five. The small-excess pair lemma forces at least two masses to be four. Call those two symbols light, and the remaining symbol of mass $H$ heavy. In the slice of a light symbol there are exactly two continuations at each further site with mass two each. This follows from the projection bound and the three-fixed binary cap as in the mass-12 argument.

For any two ternary sites $A,B$, the table of restricted masses within $U_a$ is, up to permuting the two lights at either site, one of
$$
 \begin{pmatrix}2&0&2\\0&2&2\\2&2&H-4\end{pmatrix}
 \qquad\text{or}\qquad
 \begin{pmatrix}2&2&0\\2&0&2\\0&2&H-2\end{pmatrix}.
$$
Each light sees two distinct symbols, so in the upper left block the positive entries cover all rows and columns. Four positive entries would force the heavy-heavy cell to have mass $H$, exceeding $16/3$. The two remaining possibilities are the displayed tables. In particular the two light rows never see identical alphabets at the other site.

We exclude the second table. Number the light symbols 0 and 1. Its five positive cells outside the heavy-heavy position are the edges of a path
$$
 H_B - 1_A - 0_B - 0_A - 1_B - H_A .
$$
Every internal vertex is a light symbol. At a third ternary site $C$, masses on each edge subdivide into nonnegative integers of sum two, by integrality of a four-site pattern. If one edge splits, it splits as $1+1$ on a certain pair of symbols. On each adjacent edge the split must be the same, since the shared internal vertex has masses $2+2$ on exactly two symbols of $C$. Propagation along the path would give the two light rows of $A$ identical alphabets at $C$, impossible. Each edge thus specifies a single symbol at every third ternary site.

Each of these five cells is an active triple including $a$ and has at least four distinct words. All remaining freedom is on $7-r$ binary sites, so $2^{7-r}\ge4$, hence $r=5$. The heavy-heavy cell has mass $H-2$ and uses at most two symbols on each of the two binary sites. Its mass is at most four by a four-site marginal. Thus $H=6$ and $M(a)=14$.

Each of the five edges has specified a word $w$ on the five ternary sites with mass two. Consider one such $w$. Its five-site value on those sites occurs within the full $a$ slice only on its edge, because even three of its symbols together with $a$ already use the whole bin mass two. Let $P$ count hits on $w$ and $B$ count hits on the two binary alphabets. On every other positive atom of the full slice $P\le2$. Consider
$$
 J(P,B)=\binom B2+(1-B)P(2-P).
$$
This has degree at most three and integral 32 on the full $a$ slice. The second term integrates to zero since the coordinate sets are disjoint and $B$ has mean one under the uniform law. For integer $0\le P,B\le2$ the value of $J$ is nonnegative. On the edge $P=5,B=2$, so the contribution is $2\cdot16=32$. Thus every other word of $U_a$, where $B=2$, has exactly one match to $w$.

Counting the integral of $P$ over $U_a$ now gives $5\cdot2+12=22$. If $w$ has $h$ heavy symbols, the same integral is $4(5-h)+6h$, so $h=1$. The five disjoint edges therefore account for ten units of heavy-symbol incidence. The whole slice has $5\cdot6=30$ such units. The remaining four units of mass must all be heavy on all five ternary sites, violating a four-site bin cap of two. This rules out the asymmetric table.

## 8. Two affine subspaces for each low-cost broad letter

Call the ternary sites within $U_a$ regular in this section. A light pair has excess exactly four. In fact the heavy pair costs at least six by Section 5, leaving at most five for each light pair, and Section 7 excludes five. The only remaining table is the first, called aligned. We use a flat to mean an affine subspace over $\mathbb F_2$, with its dimension indicated by its name.

### Coherent labels

Order the two light symbols at each regular site provisionally as plus and minus. Write $z_i=1,-1,0$ on plus, minus, heavy at site $i$. In the weighted inner product on $U_a$, each $z_i$ has squared norm eight and each distinct pair has inner product $\pm4$. No triangle of these inner-product signs has negative product. Otherwise flip signs on that triangle to make all three inner products negative. The three vectors then sum to zero, but pairing their sum with a fourth gives a sum of three numbers $\pm4$, which cannot vanish. Flipping signs relative to one reference site therefore makes all inner products positive simultaneously. Every word in $U_a$ uses light symbols of only one sign, if any.

### Each sign extends to an affine four-flat

Fix a sign. On regular sites use the bit one for its light symbol and zero for the heavy symbol. Encode the two choices at each of the other sites by a fixed binary labelling. Write $F_i$ for the eight words having the chosen light symbol at regular site $i$. They form an affine three-flat in the seven-bit cube by the mass-four lemma of Section 7. Each two $F_i,F_j$ meet in four words: the other chosen light symbol is one of the two balanced choices on $F_i$. Their intersection is an affine plane.

Take $F_i,F_j$ and denote their common plane by $P$. Their affine span $D$ has dimension four. If another $F_k$ does not contain $P$, its intersections with $F_i,F_j$ are distinct planes in $F_k$, hence span $F_k$, putting $F_k$ inside $D$. At least one such $F_k$ exists. Otherwise all $r$ flats contain $P$, all pairwise intersections are exactly $P$, and their union has $4+4r\ge24$ words. The opposite sign already has at least 12 words from two of its flats, contradicting $v(a)=M(a)+e(a)\le18+15=33$. Now any remaining $F_\ell$ containing $P$ is also in $D$, since it contains both $P$ and a different plane from $F_k$.

Each $F_i$ is exactly the part of $D$ where bit $i$ is one. Indeed this bit is nonconstant on $D$ (it is one on $F_i$ but only on half of any $F_j$ for $j\ne i$) and $F_i$ has eight words. The entire chosen sign sector is therefore $D$ with the all-heavy regular pattern removed. The linear parts of the regular bit functions on $D$ are nonzero and distinct, since $|F_i|=8$ and $|F_i\cap F_j|=4$. They span dimension at least three because $r\ge5$. Thus at most two points were removed, leaving at least 14 words.

Every linear part of a binary-site bit is nonzero and differs from each regular bit's linear part, because it varies on every $F_i$. All seven linear parts together span dimension four. Select a basis of four including at least three regular ones. There is another distinct nonzero linear part since $r\ge5$. On the hyperplane $F_i$ of a regular basis bit, the other three basis bits restrict to three independent linear parts. If the extra linear part introduced no fourth type on that hyperplane it would be a sum of the $i$th basis form and one other. This cannot hold simultaneously for three different regular basis bits. Therefore on some $F_i$ there are at least four distinct column types. Its eight weights are $1/2$ by the mass-four lemma. Every other $F_j$ meets it and hence likewise has all weights $1/2$.

### The full slice is a symmetric difference

Decode the two sign flats as sets $D_+,D_-$ of original words. Their intersection can only use the heavy symbols on all regular sites. For each assignment to the $q\le2$ binary sites, the mass in $U_a$ over it is integral, by the marginal constraints. Within either flat the number of words with this assignment is even, since it is zero or a power of two at least $2^{4-q}$. All words displaying a light symbol already have weight $1/2$.

The one remaining possible word for that assignment is all-heavy on the regular sites. Its restricted weight must be zero or $1/2$, since any positive nonintegral weight is at most $7/5$ and the other weights sum to a multiple of $1/2$. By parity it occurs precisely when it belongs to exactly one flat. Consequently

$$
U_a=D_+\mathbin{\triangle}D_-,\qquad
M(a)=e(a)=16-|D_+\cap D_-|.
$$

For $e(a)=14$ the intersection has two words, so the regular coordinates have rank exactly three on each flat. In particular there is at least one binary site. At any binary site within the slice, the mass of either choice is between six and eight. It is eight minus the number of common points with that choice.

## 9. The case with three broad letters at a site

Suppose $E\le43$ and a site $A$ has three broad symbols. Since each costs at least 14, these are its only active symbols and each has excess 14 or 15. At most one has excess 15. By Section 8 each gives two binary flats of size 16 on the seven remaining sites. We have six flats in all. Every word of $U$ has mass $1/2$, and $M=E\ge42$. For any four sites away from $A$, the number of words of $U$ projecting to any given pattern is even by integrality of the restricted mass.

Over $\mathbb F_2$ the six flat projections therefore sum to zero, counting multiplicities. For a given flat, if the four coordinate forms are independent its projection contributes the indicator of the full product of the four pairs of symbols. Otherwise every fibre has even size and the contribution is zero. We call a flat *active on the projection* in the former case.

Suppose a different site $B$ has a narrow symbol $b$. Its slice has exactly two choices at $A$, each of mass four. Thus $b$ is a regular light symbol in both those slices, since in a binary position each choice has mass at least six. It occurs in exactly one flat of each of the two slices and nowhere else. Indeed, every letter allowed in any flat occurs in the corresponding restricted slice, as deleting at most two common points cannot remove a whole half of a flat.

Take either of the two flats containing $b$. At any other position $C\ne A,B$ the coordinate form is independent from that of $B$ on this flat. Extend these two to a basis of four coordinate forms. In the parity identity on those four sites, fix $b$. Only the two specified flats can contribute. Both must be active on this projection and their products on the other three sites must coincide. Thus they have identical binary alphabets at $C$, for every such $C$.

The two sign sectors lie in one box using two symbols at $A$, at most three at $B$ and two at every other site. They contribute mass at least $7+7=14$ since each sector has at least 14 half-weight words and the anchors differ. The mixed cap $208/15<14$ gives a contradiction.

### The remaining ternary sites

It remains to exclude the case of no narrow letters when there is such a site $A$. Every site now has at most three symbols by the excess budget. There are at least seven ternary sites since six ternary and two binary restrictions have mass cap 40 and $M\ge42$. This cap follows by fixing the two binary choices and applying the two-fixed six-ternary bound ten to each of the four assignments.

At any remaining ternary site each letter has mass at least 14. A flat uses two symbols and supplies mass at most four to each, since it consists of sixteen half-weight words before the cancellations. Thus each of the three symbols occurs in at least four of the six binary alphabets. The total is twelve memberships, forcing equality. Each of the three possible two-symbol subsets therefore occurs twice, defining a perfect matching on the six slots. A globally binary site always has the same two-symbol subset in every slot.

### A small parity identity

Represent the three two-symbol subset indicators of a ternary alphabet over $\mathbb F_2$ as the three nonzero vectors in a two-dimensional space. For each of $d=3,4$ positions assign each of its three vectors to two of six slots, thus defining a matching at each position. Form one pure tensor per slot, taking its vector in each position. If a subset of these six tensors sums to zero, then:

- For $d=4$, each tensor used occurs an even number of times.
- For $d=3$, the same holds unless all six slots are used and the three matchings are pairwise edge-disjoint.

Here equality of two pure tensors means equality of their vectors at each position, as the only nonzero scalar is one.

**Proof of the identity.** Group slots into pairs by the first position. Since the three nonzero vectors add to zero and any two form a basis, the sums of the selected residual tensors in the three groups are identical. Denote this common tensor by $T$. If $T=0$, each participating slot is paired with an equal tensor, as required.

Suppose $T$ is nonzero and pure. Each group uses either a single copy of $T$ or two residual tensors differing in exactly one coordinate. Indeed, a sum of two products differing in at least two coordinates has a matrix flattening of rank two, and identical products sum to zero. Let $s$ count singleton groups and let $d_j$ count double groups differing at residual position $j$. Among the selected slots the $j$th factor of $T$ occurs $s+2(3-s-d_j)$ times. In a group differing there, the two distinct factors sum to the third vector, so neither equals the factor of $T$. Global multiplicity two gives $d_j\ge(4-s)/2$ at each of at least two residual positions. Their sum is at least $4-s$, contradicting $\sum_j d_j=3-s$.

Otherwise each group uses both slots, with residual products differing in at least two positions. If a residual position is identical within any group, flattening $T$ in that position has rank one. It must then be identical within each group since a difference there together with another difference would give rank two. Moreover the common factor is fixed by that rank-one flattening. This violates multiplicity two. Hence each pair differs in every residual position. Applying the same argument starting at each position shows that an unpaired zero sum requires pairwise edge-disjoint matchings and all six slots.

For $d=4$, such a sum would express $T$ in each group as a sum of two three-factor products differing in all positions. This decomposition is unique up to interchange. Contracting the first residual position against arbitrary linear functionals yields a two-dimensional space of matrices spanned by the two remaining products. The only nonzero rank-one elements in that span are those products themselves, since their sum has rank two. They are thus determined by $T$, and their linear independence uniquely determines the two first factors. Consequently all three groups use the same pair of residual products, violating multiplicity two. This proves the identity.

The auxiliary checks in [check_tensors.py](check_tensors.py) and [audit556.py](audit556.py) independently test this identity using binary and ternary vector coordinates respectively. A globally binary site can be dropped from a tensor relation since it contributes the same nonzero factor in every slot.

### Concluding the parity argument

Fix one of the six flats. There are six or seven ternary positions besides the anchor $A$. The corresponding linear forms on the chosen flat are all nonzero. At least five are regular in its own slice and give distinct forms. Every form of a remaining binary partner in this slice differs from those regular forms.

If the forms at the globally ternary positions span rank four, any independent pair extends to a basis among them. In that four-site projection the chosen slot contributes, so the four-factor identity forces a second slot with equal factors at all four sites. Thus the chosen slot has the same matching partner at the two original positions. This implies that its mate is constant across all globally ternary positions, including a pair with coincident forms by comparison with a third independent form.

Otherwise the globally ternary forms have rank three, since at least five of them are distinct and nonzero. There is exactly one globally binary position and its form completes the rank to four. The six globally ternary forms are distinct, because at least five are regular in the slice and the possible sixth differs from each of them.

Among these six positions two give the same mate to the chosen slot, which has only five possible mates. Any third position outside the span of the two corresponding forms extends them to rank three. Append the globally binary position to get a basis. In the three-factor identity the exception is impossible since two matchings share the chosen edge. The same mate is therefore forced at the third position. The only remaining possible position has form the sum of the first two. It makes an independent triple with the first form and one outside their span, so it has that mate too.

In both cases two flats have identical binary alphabets away from $A$. They cannot be opposite signs of the same anchor letter, since the two signs choose different pairs at every regular site. Thus they have different anchor letters. Their two sign sectors together give mass at least $7+7=14$ in a binary box on all eight sites, contradicting the cap $64/5$. This finishes the case with three broad letters at a site.

## 10. Conclusion for quantum states

The two cases exhaust $U\ne\varnothing$ with $E\le43$. Every law in the theorem therefore has $U=\varnothing$, in which case its 512 positive weights are all one, or $E\ge44$, in which case its support has at least 556 words.

For an AME(8,4), the diagonal entries of each four-site reduced state in a local product basis are uniform. Hence the squared coefficient moduli satisfy the theorem. To exclude the 512 case we recall the argument in [Titov, §6](https://github.com/DTitovAI/physics-commons-research/blob/9aff21c9753200bcf118837abf4086bfd31639b3/problem-78-gap/proof.md). At equality every four-site bin contains exactly two words. Distances one and two are impossible by the two-word test.

Suppose two words differ on exactly three sites, with respective triples $u,v$ and a common five-letter suffix $z$. In the eight-word fibre of $u$, take an edge joining two suffixes $z,z'$ that match in one more coordinate. Flatten the amplitude tensor into rows indexed by the triple and that coordinate and columns indexed by the other four positions. The two rows for $u$ and $v$ with the shared fourth symbol are orthogonal. The first row has precisely two entries. Sharing the column for $z$ with the second row forces them to share the other column too, so $(v,z')$ occurs.

Connectivity propagates this pairing throughout the fibre. The ratios of the amplitudes at $(v,y)$ and $(u,y)$ have modulus one and opposite signs across every edge by the same two-term orthogonality. This contradicts the odd cycle in the nonbipartite graph. Consequently all distinct words are at distance at least four. Their support would be an orthogonal array of index two and strength four on eight four-letter sites, with 512 rows and minimum distance at least four. [Chen’s array theorem](https://github.com/bochencs/frontier-p78-ame84-support-516/blob/dbfa098b807400f57152e2686b5feaf6bde2f1ef/Proof.md) excludes it. The independent [enumeration](arrays.cpp) here reproduces that result. This proves the quantum corollary.
