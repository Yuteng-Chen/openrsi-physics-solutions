# Closing the leading layer once opposite endpoints vanish

Use the word notation of the [proposal](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/reduction.md). Write B(K)=Z⁻¹KZ. The two letters named in an endpoint type below need not be adjacent. Take r≥9 and N sufficiently large for all translated words to have unique canonical representatives.

## A one-sided lemma

Let K and B(K) have width at most r. Suppose K has no length-r coefficients with endpoints D,D or D,U. Then K has no length-r coefficients with endpoints D,X.

For an interior p of length r−3, put h(p)=K[D p I X]. These are precisely the potential D,X terms, since a neighbor of X must be I. Fix any v of the same length with D v valid. In the zero length-(r+1) coefficient B(K)[UD v IX], distinguish terms according to whether the right side expanded. An expansion means the last letter of the output comes from the identity just beyond the input's right edge.

1. If v ends in I or U, the right-expanded part of this coefficient equals the right-expanded part of B(K)[UD v DU]. Indeed, the last original letter must be D. The replacements at this site and at the added site giving IX and DU respectively both have product coefficient −1. Both choices are valid for this v. Moreover the DU suffix has no contributions without right expansion. Without right expansion a length-r input must expand on the left from D, with no loss on the right. It therefore ends in X by hypothesis, with penultimate I, and this I cannot become D. Thus the right-expanded part is zero.
2. If v ends in D, the right-expanded part cannot occur. The neighbor before the expanding D was originally I or U, neither of which can become D.
3. If v ends in X, replace this last X by I to obtain v'. An X in this position must have arisen from I by the replacement I→I−U−X because of the adjacent expanding D. Conversely in every right-expanded contribution to UD v' IX that I in v' also comes from I, since its original site could only be I or U. Both neighboring output letters are I. The two right-expanded contributions therefore have opposite coefficients. The latter vanishes by case 1.

Consequently only non-right-expanded terms remain. They necessarily arise from length-r input D p I X, with the leading D retained and an added −U at the left, and with the final I X retained. The resulting vector of coefficients is −A h, where A is the proposal's local replacement on p with original boundary letters D and I and with the left D retained. Its rows and columns run over all strings p of length r−3 for which D p is valid. It is triangular with diagonal 1 in order of #U−#D. Indeed no replacement decreases degree, and the only possible nontrivial degree-preserving replacement I→−X requires an adjacent D or X that must itself remain in place at unchanged degree, making the output invalid. Thus h=0.

By reflection the same lemma excludes X,D if D,D and U,D are absent. Neither use requires a commutation hypothesis.

## Application and the final XX term

Write Q'=(RQR⁻¹)ᵀ and H=B(Q), so H=J B(Q')ᵀ J. The transformations J and R are diagonal signs and nonzero activity scalings. Assume Q,H have width at most r, and both lack the four length-r endpoint pairs DD, UU, DU, UD. This assumption on Q passes to Q'. The lemma and its reflection applied to Q and Q' remove DX, XD, UX and XU from Q. For H the same conclusion follows by applying the lemma to J H J and Hᵀ, since

    B(J H J) = J Q J,           B(Hᵀ) = J Q' J.

Here we used B⁻¹(K)=J B(J K J) J. Thus at length r only XX is possible on each side.

Fix any w such that X w X is valid at length r. Its two outermost letters are I. In B(Q) form the combination

    H[X w X] − H[U w X] − H[X w U] + H[U w U].

All contributions from shorter words vanish in this combination, as at least one side expanded and at that side the two choices −U and −X have the same coefficient. Both choices are valid beside the I in w. The only length-r inputs have endpoints XX, so neither side can expand. On these endpoints both choices U and X again have identical coefficients because X→X+U. Hence the combination is zero. The last three terms vanish by the endpoint exclusions for H, giving H[X w X]=0. Exchanging the roles via B(J H J)=J Q J shows Q[X w X]=0 as well. This contradicts a nonzero leading layer and completes the conditional reduction.
