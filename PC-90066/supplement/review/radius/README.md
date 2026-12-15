# Independent check of the PC-90066 radius

**Verdict.** The stated exclusion at Frobenius distance at most 3/4 from the phase orbit passes this audit. The claim covers scalar Hermitian fits with unit diagonal on one copy. The check does not address larger distances, arbitrary block fits or the minimum graph order.

## Reproduction

From the supplement directory, run `bash verify.sh`. The checker reads the original dual data from the parent PC-90066 directory. The checker needs a C++17 compiler, Python 3, NumPy, SciPy and SymPy. It reads only cases.json and dual.json. The [run log](check.log) identifies these inputs by SHA-256. [The independent checker](radius.py) builds the quadric directly and checks that the cases correspond exactly to the earlier theta representatives. It verifies 252 permutations against adjacency and checks transitivity and complete coverage of rooted deletion triples. It does not recompute the earlier theta dual inequalities.

## Gram certificate

For each remaining graph the checker selects 22 candidate columns B of the integer matrix 2I−A by pivoted QR. Exact integer checks of an inverse numerator and denominator for BᵀB verify independence. Forming P = I−B(BᵀB)⁻¹Bᵀ and verifying (2I−A)P = 0 gives the exact kernel projector. The trace is 86. The ensuing entrywise rounding error is checked against the exact numerator. This construction is independent of the Schur complement used in the original checker.

The real and imaginary edge coordinates are orthonormal for the real Frobenius inner product. The phase tangent is the image of the transposed incidence matrix in the imaginary coordinates, up to a nonzero scalar. Thus for a nearest phase conjugate the imaginary coordinates annihilate the incidence penalty. The two compressed forms have the stated plus and minus signs.

For each of 68 shifted Gram matrices, Cholesky after a secondary shift of 3·2²⁹ proposes a rounded triangular factor. [The integer product](dot.cpp) uses signed 64-bit accumulation after widening each factor. Absolute partial sums are bounded by 1566·2⁴². Floating-point linear algebra only proposes witnesses. Strict positive diagonal dominance of each integer residual proves the 108/1024 floor. This avoids any dependence on floating-point dot-product reduction order in the original CPU check. The smallest row margin was 1,251,513,287 in scaled units.

## Analytical checks

The rounded-projector perturbation bound leaves more than 0.32². Weyl separates the 22 leading eigenvalues. Compressing their spectral part and using equality of the two off-diagonal Frobenius norms gives a tail coefficient at least 41/250, strictly above 0.163. Pairing eigenvalues in algebraic order preserves the Hoffman–Wielandt estimate. The centered derivative and Taylor remainder bounds then give the stated strict increase for positive distance through 3/4. The checker repeats the scalar comparisons as rational inequalities. At zero distance the trace square-root is unchanged. The underlying theta and baseline costs are inputs from the earlier proof.

This is an independent computational and mathematical audit. The full operator argument has not been formalized in a proof assistant.
