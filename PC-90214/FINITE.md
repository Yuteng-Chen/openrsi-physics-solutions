# Verifying the complex-activity result through 42

Define $m=r-5$ and $j=m-5=r-10$. We use two overlapping proofs at the intermediate lengths.

* For $r\le8$ use the [proposal's certificate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/finite.md). At $9\le r\le14$ run [newton.py](newton.py) through $m=9$ using the [terminal slice argument](NEWTON.md). This calculation was also extended separately through $r=24$.
* For $15\le r\le42$ use [the two obstruction polynomials](all-ranges.md) and the [monic obstruction](units.md). The common divisor of the three integer polynomials has no roots outside $-1$ at each of $j=5,\ldots,32$. Only a necessary condition is needed. For even $j$ the monic obstruction repeats the positive-coefficient obstruction multiplied by $z^4$.

At $j=3,4$ the [column computation](array22.log) leaves nonconstant residual factors. The slice test handles both lengths $r=13,14$. Failure of a necessary test to exclude an activity does not produce a charge.

## Diagonal algorithm

The call for each word computes its entire polynomial with integer coefficients. In [diagonal.py](diagonal.py) the characters o, e, a and b mean $J,E,F_1,F_2$ respectively. The coordinates and fixed bits are exactly those in the array argument. For each vertex $(i,t)$ define $d=t-2i$. The edge from $(i,t)$ to $(i+1,t+2)$ joins consecutive column indices in the same layer $d$. The edge to $(i,t+1)$ joins the same column index in consecutive layers. Each layer's indices form an interval, checked in the script. Thus a layer is an independent path word subject to its prescribed bits.

Before processing a layer the table at a mask $y$ sums the weights of all assignments to previous layers whose last occupied set is disjoint from $y$. For a new word $a$ discard it if it fails a prescribed bit. Otherwise take the table entry at its intersection with the preceding interval and multiply by $z^{|a|}$. This includes all interlayer constraints exactly once. To produce the next table apply the disjointness matrix on the current path, using the two subset transforms with signs between them. The transform follows from inclusion-exclusion over the common occupied positions, all subsets of which are still independent. The initial table has value one at the empty mask, and the answer is the final table at mask zero. A domain with no vertices has polynomial one.

All arithmetic in the three obstructions is exact. The reciprocal obstruction has constant term $-1$, so $z$ cannot divide the gcd. The diagonal program removes all powers of $z+1$ and requires the remaining gcd to equal one. The [log](final-diagonal.log) lists each actual length separately. It establishes no induction on this gcd.

## Independent checks

The [column implementation](array_check.py) traverses the array in increasing horizontal position after tabulating suffixes from the right, with shifted exclusions across columns. A different recursive compatibility routine accounts for disjointness. [compare.py](compare.py) compares all coefficients of nine word polynomials for each $j=1,\ldots,22$ against the diagonal calculation, and the direct word rules at $j\le5$. The [agreement log](compare.log) includes those small checks. [parity.py](parity.py) performs direct time-row enumeration on the leading-degree tests, while [block_check.py](block_check.py) checks several block identities in rational arithmetic. These diagnostics are distinct from the proof by exact polynomial gcds.

The reductions of [the first finite proof](hard/end.md) and [the independent slice test](NEWTON.md) both rely on the same initial word argument. Their agreement supplies an independent computational check through 23 and a separate overlap with the array calculation. No independent implementation is claimed for every length up to 42.
