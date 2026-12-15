# PC-90058 · independent review and Lean verification

I reviewed the main proof and the half-order qubit supplement on 15 December 2026. I found no material mathematical error in the stated bounds, equality conditions or stability estimate. The two-dimensional supplement optimizes only the order-one-half expression. It leaves minimization over the Chernoff order in the interior qubit problem open.

The [Lean file](Main.lean) proves selected algebraic portions of these results. It uses Lean 4.35.0 and imports only Std. The [execution log](run.log) records a clean run with warnings treated as errors. The seventeen printed dependency lists contain only the standard Lean foundations propext, Classical.choice and Quot.sound. The proof contains no placeholders, native decision shortcuts or additional axioms.

## Reproduction

With Lean 4.35.0 on the executable path, run the following in this directory.

~~~sh
lean -DwarningAsError=true Main.lean
~~~

The optional [replay script](replay.py) records timestamps, the version and the file hash. To use the Lean executable on the current path, run

~~~sh
python3 replay.py
~~~

## Formal scope

All scalar claims are proved in a linearly ordered commutative ring. Positive-denominator identities are cleared before invoking them. A square root is specified by its nonnegativity and square. A real function or quantum state is not constructed inside Lean. The inputs connecting these algebraic statements to the manuscript are explicit hypotheses.

| Result | Checked in Lean | Inputs outside the formal proof |
|---|---|---|
| Secant sharpness and balance | **threePointSharpness** verifies the diagonal three-outcome overlap identity for every pair of endpoint powers. **balancedIdentity** derives the balanced projective coefficient identity. **envelopeAndRigidity** derives the two lower bounds, strictness below the endpoint and necessary equality conditions. | The matrix secant bound, feasibility of the mixtures, the exponential substitutions and the universal optimized coefficient inequality. |
| Folded comparison in §3 | **reflectedKernel** proves the kernel comparison and reflection identity. **foldedComparison** proves strict increase of the piecewise conditional mean as the lower representative increases and the larger-point probability increases. **covarianceIntegrand** gives the negative sign for two distinct draws under the decreasing likelihood ratio. | The tilted density, monotonicity of its likelihood ratio, integration of the covariance and differentiation of the optimizing order. |
| Stability in §5 | **stability** proves the complete scalar combination of both square-root costs in (6). **exponentObstruction** gives a nonasymptotic squared-distance lower bound on the commuting example. | The quantum envelope, mixture representation, projector and purification estimates, hyperbolic identities and the existence of a limiting sequence of positive deficits. |
| Qubit reduction and minimization | **blochReduction** proves the transformed numerator and squared denominator. **derivativeNumerator** and **slopeDecreasing** verify the formal slope expression and its strict decrease. **noInteriorMinimum** directly proves the endpoint minimum by a separate algebraic argument. | The Bloch and Cayley–Hamilton formulas, physical attainability of the two endpoints and the substitutions giving their stated values. |
| Qubit branch selection | **branchFactor** and **branchChoice** prove the factorization and compare both nonnegative branches. **lowWidthBracket**, **highWidthDecreasing** and **threshold** prove the threshold test and uniqueness of a crossing if one occurs. | Existence of a root in the high-width regime follows from continuity and the opposite signs at the endpoints. |

### How (6) is represented

In **stability**, $t=t_0$, $z=\sinh w$, $k=\tanh(h/8)$ and $e=\delta/k$. The variables $x,y$ are the differences $p-p_0,q-q_0$. The relation
$$
 (1+(t-d)z)^2-((x+y)z)^2=1
$$
is exactly the hyperbolic identity after substitution from (4). The symbols $X,Y$ have the sign choices of absolute values. The component costs $u,v$ satisfy $u^2+v^2=E$ with $Ed=d-T$. The input trace-distance estimate is $\mathrm{cost}\le X+Y+u+v$. The output is $\mathrm{cost}\le R+S$ with $R^2z=e^2z+2e$ and $S^2t=2e$, both roots nonnegative. In particular the proof deduces the error budget from the deficit and both order inequalities $T\le d\le t_0$.

For the qubit obstruction write $C=\cosh(c/2)$, $m=\cosh(w/2)$, $z=\sinh w$ and let $D$ be the sum of the two distances to an extremizer. From $\delta m\le C-1$ and $(Dz)^2\ge4(C^2-1)C^2$, **exponentObstruction** proves
$$
 D^2 z^2\ge 8m\delta .
$$
This makes the square-root obstruction quantitative for every member of the example. The manuscript's positive deficits tending to zero then exclude larger exponents.

### Algebraic proof of the qubit endpoint test

The theorem **noInteriorMinimum** works for $0\le a<x<b\le1$, $0<y<1$ and $0<t\le1$. Write $N(x)$ and $D(x)$ for the numerator and squared denominator of the reduced formula, $d=\sqrt{D(x)}$, $w=\sqrt{D(v)}$, and $P(x)$ for the stated derivative numerator. The following algebraic identities provide a separate route to the endpoint minimum. Put $A=1+x+v+y(xv+t)$. Then
$$
 A^2-D(x)D(v)=(1-y-y^2t)(v-x)^2.
$$
Since $A+dw>1$, for $v\ne x$ this gives $A-dw<(1-y)(v-x)^2$. Also $0<N(x)\le D(x)$. The identity
$$
 (N(v)d-N(x)w)d
 =(v-x)P(x)-(1-y)(v-x)^2D(x)+N(x)(A-dw)
$$
now implies $N(v)/w<N(x)/d$ whenever $(v-x)P(x)\le0$. Choose $v=a$ for $P(x)\ge0$ and $v=b$ otherwise. This strictly excludes every interior minimizer without invoking a derivative or the mean value theorem. If the feasible endpoints coincide, the comparison is unnecessary.

## Independent checks of the analytic inputs

The Fréchet derivative under the integral is controlled by a positive spectral lower bound, and the self-adjoint trace pairing gives the stated sign when tested on both parts of the difference. Equality requires both trace slacks to vanish. The positive resolvent kernel transfers the resulting support equalities to the state operators themselves, including when the original difference has a kernel.

For the coefficient, the tilted kernel expectation has the indicated second derivative in the probability parameter and vanishes at its two ends. The folding argument gives strict comparison on a positive-measure set. The strict concavity and positive common derivative at the interior maximizing order supply the sign of the optimized derivative. These are the analytic steps connecting the checked kernel inequalities to the coefficient.

At the stability stage a zero direction of a compressed state would have zero quadratic form in both component states. This contradicts the faithfulness of their interior mixture. Projecting a purification gives the claimed component distance. The two replacement weights of each component sum to one, so no multiplicative factor is missing. For extremizing qubits the two supports are orthogonal lines, giving $\rho_*+\sigma_*=I$ as required for the lower bound.

The qubit generalized-eigenvalue product and trace give the stated relation between $x$, the two determinants and $T$. At fixed $h,T$, the two endpoints correspond respectively to equal spectra and to maximal feasible imbalance. Both constructions remain faithful in the stated positive-distance range. The algebraic comparison above applies between them regardless of whether intermediate points require a separate realizability argument.

The original Python checks reproduced the supplied output byte-for-byte. They are regression checks. This review is internal and gives no official certification or priority claim.

## Reviewed source hashes

| File | SHA-256 |
|---|---|
| proof.md | b13dec339c5591950fc357014e7df7a200a7e14ce553f7a8587e18d6d64965b4 |
| qubits.md | f6606e71c13d499108a6193499e19297a78f0ed7d918ce61f6b4d789db389444 |
| check.py | 901f06da5ad1d7b15af65916d84c7e71a90e38514609cdb68be1e3ff84996b05 |
