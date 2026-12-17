# Two all-range boundary identities for PC-90214

This note uses the canonical word basis and the simultaneous replacement table of Zhang and Cui, [reduction.md](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/reduction.md). Write B(Q)=Z⁻¹QZ and Q'=(RQR⁻¹)ᵀ as there. Coefficients below refer to translation sums for sufficiently large rings. All invalid words have zero coefficient. The prime is involutive. If Q commutes, then H=B(Q)=J B(Q')ᵀ J, so Q' also commutes. Let r be the actual greatest nonempty word length of Q.

## Exact width preservation for r≥5

The proposal's argument excludes DD and UU endpoint pairs at length r for both Q and Q'. A terminal X cannot extend outwards under B because X becomes X or U and both forbid any neighboring U or X. A terminal U cannot extend either. Consequently H has length at most r+1. At length r+1 every output has both endpoints in {U,X}. Indeed both expansions of a length r−1 input have this property, while for a length r input with just one expansion the opposite endpoint is U or X. Transposing the corresponding statement for Q' shows that the only possible endpoints are XX.

Write a hypothetical such term as XwX. Both boundary letters of w are I. Form the coefficient combination

    H[XwX] − H[UwX] − H[XwU] + H[UwU].

Every contributing branch expands at least one side. On that side the added letter has equal coefficients for U and X, and w has a neighboring I so neither is forbidden. The combination vanishes term by term. The previous endpoint restriction now gives H[XwX]=0.

Conversely B⁻¹(M)=J B(JMJ) J. Since B⁻¹(H)=Q and B⁻¹(JHᵀJ)=Q', if H had greatest length s<r then  r≤s+2. For r=s+2 the two-sided growth would have both endpoints U/X in Q and by transposition D/X in Q, again impossible by the same mixed difference, with signs changed as needed. For r=s+1 first exclude DD endpoints at length s in H by the triangular two-sided growth argument applied to B⁻¹(H) (length s+2 absent). Likewise exclude UU by using B⁻¹(JHᵀJ). Then the one-sided argument applies. Under B⁻¹, expanded U and X have opposite signs so use a sum in place of a difference at each endpoint. Thus H and Q have equal actual greatest length.

## Recursion on mixed leading endpoints

For |p|=r−3 put f(p)=Q[D p I U], g(p)=Q[D p D U]. Then

    f(p) = −g(p)                      if p ends I or U,
    f(p) = 0                          if p ends D,
    f(p) = g(p with final X→I)        if p ends X.

Restrict to valid D p I U. We have already excluded length-r words with DD endpoints. Consider the zero difference H[UD v I U]−H[UD v I X] for |v|=r−3. All right expansions cancel because the penultimate letter is I. Inputs ending X cancel too since X→X+U. Thus one needs an original D at the first position, left expansion and preservation of that D, contributing factor −1. The only remaining input possibilities at the right are I U and D U, with the penultimate letter going to I. All other positions are subject to the usual replacement rule.

Let A be the linear map on interiors p formed by the same replacements, keeping the left external D fixed and the right external I fixed, with invalid outputs removed. It has unit triangular form in order of interior degree #U−#D. All changes increase degree except a spectator I→−X, which at unchanged degree would be adjacent to a surviving D or X and is impossible. For the fixed D at the left boundary, the same obstruction applies.

For an input D p D U the external D at the right changes the interior computation from A(p) to A(p)−A(p with last I→X) when p ends I, and leaves A(p) alone when p ends U. To see this, if the preceding letter is D or X the final I was already subject to the replacement and the subtracted input is invalid. If the preceding letter is U the new U,X options are forbidden and the subtracted input is invalid. In the remaining case the preceding letter is I. Subtracting A with a final X supplies exactly the extra options −U−X. Newly induced changes of the preceding I cannot survive next to either of these two letters. No other changes occur. Since g vanishes for p ending X or D, the coefficient difference is the negative of A applied to the vector in the asserted recursion, moved to one side. Invertibility proves it.

Reflection and the prime involution give the other directions. In particular, every highest-length coefficient with one D endpoint and one U endpoint is determined by the subset with both adjacent inward letters alternating with the endpoints. These constraints do not yet settle the full problem or isolate −1.

## Additional mixed and occupation constraint

Write h(p)=Q[D p I X], and let P retain only indices v ending in U or I. Then

    P A(f+h) = 0.

Indeed compare the two zero coefficients H[UD v DU] and H[UD v IU] for v ending in U or I. Every expansion on the right has an original terminal D, for which the choices D and I have equal coefficient and are both allowed with this v. They therefore cancel. The same cancellation applies to an original penultimate D when only the left side expands. The remaining terms are the left expansions of D p I U and D p I X. Each contributes to the IU suffix only and has exactly the interior transformation A. In particular h on the indices ending in U or I is determined by f and the remaining entries of h, since the corresponding principal restriction of A is triangular and invertible.

The file check.py checks the two local identities in widths five to eight with the proposal's algebra.py. Its second comparison uses the equivalent DU versus IX test after the first identity.
