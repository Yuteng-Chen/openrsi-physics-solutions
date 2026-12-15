# PC-90066 mathematical review and Lean scope

## Finding

The reviewed manuscript concerns all four-vertex deletions of the 112-point quadric. This is a negative result about edge-pattern fitting matrices. The argument does not give a smaller separating graph or a lower bound on the unrestricted assisted capacity.

The original factorization argument needed a correction. From $R_q^k\|B\|_p^p\le(N\|B\|_p^p\|S\|_p)^q$ one gets $C_p^{1/k}\ge n(R_q/n)^{p/q}$. The original manuscript used exponent $1/q$, which agrees only at $p=1$. The [revised manuscript](../proof.md) now covers all finite real $p\ge1$. For $p\le12$ it exploits the rank-22 gain with a new power of $L/n$. For $p>12$ it uses two interpolation points and a different bound on $R_q$. The manuscript supersedes the earlier exponent argument.

## What Lean checks

[Main.lean](Main.lean) uses Lean 4.35.0 with Std only. The theorems hold in an arbitrary linearly ordered commutative ring. Nonnegative variables satisfying square equations represent the required roots. All five main conclusions and the endpoint estimate were checked with warnings treated as errors. The [Lean log](run.log) records the exact standard dependencies for each theorem, namely propext, Classical.choice and Quot.sound. There are no added axioms or proof placeholders.

- **spectralMargin** starts with an arbitrary list of 21 nonnegative roots, padded by zeros if necessary. Its hypotheses are the eigenvalue cap, negative-root equation, edge range, Rayleigh bound and two trace identities. It proves $10L^2>108\cdot271$. The proof derives a uniform minorant $100000z\ge244948-20413d-1108d^2$ when $z^2+d=6$ and $4d^2\le27$.
- **rankWitness** proves every represented positive eigenvalue is strictly larger than $17/5$, hence no padded zeros survive. **exceptionalMass** derives the bound 116 given the additional interlacing inequality $s\le14$.
- **thirteenth** proves the endpoint inequality for $K=22(116/22)^{12/13}(220/271)^{11/13}$. **gridBound** proves the absorption and iteration for every natural power from the one-coordinate subadditive losses and the power bounds $P_q\le KG$ and $L_q\ge GR_q$. It treats eigenvalue multiplicities by summing over a list and representing the common eigenvalue with multiplicity 86 separately.
- **thetaScore** proves $1000\langle J,X\rangle<27045$ from diagonal dominance of the integer residual, the scalar consequences of positive semidefiniteness, unit trace and the dual trace-product identity. The proof explicitly sums the two-entry inequalities over both indices.

## Remaining mathematical inputs

The file does not formalize the graph construction, reflection orbits, matrix interlacing, Rayleigh principle, singular-value truncation, fractional powers, Schatten product inequality, or the identification of the abstract grid with a tensor-product matrix basis. The real-power comparison giving $P_q\le KG$, the Hilbert–Schmidt stack bounds and the passage from positive norm products to logarithms are paper arguments. The finite numerical input to thetaScore is checked in Python, outside Lean. These results are component checks of a mathematical manuscript.

## Independent checks

The [alternative audit](audit_theta.py) reads the same 34 integer matrices and constructs all projective points independently. It checks 252 induced permutations explicitly against the adjacency matrix. Transitivity on points and coverage of 221,815 rooted triples verify coverage of all four-deletions. For each integer dual matrix $M$, NumPy proposes an integer factor $B$ from a Cholesky decomposition of $M-I$. Python integer arithmetic verifies that $2^{40}M-BB^T$ has strictly positive diagonal dominance. Rounding cannot produce acceptance of a matrix that fails the exact test. The original Bareiss checker was also replayed.

[LargeP.lean](LargeP.lean) proves the rational chord endpoint checks, interpolation weights, two loss bounds, gain in the constant term and the combined estimate for the large-p case. The power and secant comparisons used as inputs are analytic. The theorem finalExponent handles the last exponent calculation for arbitrary real parameters in logarithmic coordinates given the log-product inequality, the strict log margin and $q(p+1)=p$. This covers the step where the original proof failed. See [the full Lean output](run.log) and [the independent theta audit](theta.log).

Run these commands in this directory with Lean 4.35.0 on PATH and Python with NumPy.

~~~sh
python3 replay.py
python3 -B audit_theta.py ../dual.json
~~~
