# Correlated scalar fits on strong products of integral normal Cayley graphs

Yuteng Chen · Nanyang Technological University · [PC-90066](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012) · Negative result

**Can joint edge weights succeed when each graph fails separately?** In commuting real symmetric fitting spaces, the minimum trace of the square root of the absolute value multiplies exactly. The coefficients may depend jointly on all coordinate relations. A spectral slice reduces the problem to one factor at a time. The proof also gives the identity for every positive trace power.

[Read the proof](proof.md). Applying it at exponent 1/2 to the [single-copy data](../supplement/cayley/method.md) excludes a strict advantage over theta for every finite strong product of graphs covered by that calculation. Of 1,092 group types of orders 2–108, 816 allow a separate weight per selected rational class and 276 allow only the identity and adjacency matrix in each factor. This does not exclude arbitrary fits or improve the unrestricted 109-vertex bound.

The earlier [#1112 comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/1112#issuecomment-7741184916) supplied the single-copy comparison. The product theorem is the additional result. It uses [Li's scalar cost](https://arxiv.org/abs/2612.15316v1) and [Godsil and Spiga's characterization](https://arxiv.org/abs/1402.5494). See [sources and work log](log.md) and [technical excerpts](trace/README.md).

## Reproduction

In this directory with Python 3.10+ and Lean 4.35.0 (Std only), run

    shasum -a 256 -c SHA256SUMS
    sh verify.sh

The [recorded output](checks.log) has two parts.

* [Slices.lean](Slices.lean) checks aggregation of the slice inequalities and induction over any finite chain, over an ordered commutative ring. The inputs are the one-coordinate inequalities and the spectral mass identities encoded by the chain. Diagonalization, analytic estimates, upper attainment by approximation and graph theory are proved in prose.
* [example.py](example.py) independently minimizes the affine two-factor example for the cycles of lengths six and four. Their adjacency spectra are the pairs of eigenvalues and multiplicities in the script, from twice the cosines of equally spaced angles. On the product the eigenvalues are $1+sx+ty+stz$. All three variables are free. The square-root sum is concave on each fixed-sign cell and grows to infinity with the coefficient norm by column independence. Thus a minimum occurs at a vertex, by moving along lines in each face to a boundary of no larger value. The script solves every full-rank choice of active equalities over the rationals, deduplicates, and encloses square roots between consecutive multiples of $10^{-24}$ by integer squaring. It finds 32 product-space vertices including 24 with $z\ne xy$. The joint optimum interval overlaps the product of the two independent intervals. This is a check of one example. The exact identity follows from the proof.

The theorem needs no external data. To replay the finite inputs for its application, use the same checkout and follow the [earlier verification instructions](../supplement/README.md) and [GPU regeneration guide](../supplement/cayley/README.md). In particular, the complete 25–32 class screen depends on the archived CUDA search. There is no official checker for this problem.
