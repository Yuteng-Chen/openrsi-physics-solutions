# Source and overlap checks for PC-6521

Public sources checked on 15 December 2026. This is a scoped literature review. It cannot establish priority or exclude unpublished or unindexed results.

## Problem and previous submissions

- [Physics Commons PC-6521](https://openrsi.foundation/openrsi-physics/#commons/p/PC-006521) and [pinned catalogue JSON](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/73971ce4374fd506aef1baf4988cc5a035c843af/data/commons_founding.json), entry PC-006521. The catalogue's review date is 1 December 2026. Its open part asks for generic sources in fixed smooth strictly convex domains beyond balls and planar ellipses. Its scoped Lean milestone is the affirmative conjecture for all such domains. The submitted result restricts the table to an arbitrary ellipsoid.
- [S. Tabachnikov in *Open problems in billiards and quantitative symplectic geometry*](https://arxiv.org/pdf/2602.12896v1#page=19), 13 February 2026. The relevant question is on p. 19 under the contribution heading on p. 18. The catalogue's source title points elsewhere in the same compilation.
- The [accepted-contributions data](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) contained 749 solution records when rechecked at 13:03 UTC. No solution entry for PC-6521 was located. A public [GitHub issue search for PC-6521](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-6521%22) also returned no matches at that time. A separate scan of 1,071 available issue titles and bodies, both open and closed through issue 1073, found no match for the problem number or terms including reflected wave fronts, Keplerian shear, spheroids, Tabachnikov and the prior preprint identifiers. This scan did not cover nonpublic items or all comment threads.
- [PC-1605](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001605) asks about generic smooth convex **planar tables** and **every** interior source. Those are different quantifiers. The present result does not settle PC-1605.

## Earlier mathematical work

1. [A. Ferudun, *On Tabachnikov’s Question on the Density of Reflected Wave Fronts: Balls and Ellipses*](https://zenodo.org/records/23454031/files/AMR-129-0019-paper.pdf), unrefereed preprint, 18 October 2026. Theorems 1.2–1.3, p. 2, concern balls and planar ellipses. Lemma 2.1 and Proposition 2.2, pp. 3–4, give the Fourier averaging approach. Sections 4.1–4.4 discuss separated coordinates, linearization and the frequency tests in a planar ellipse. These were important methodological antecedents. The planar special cases in the supplement retain that attribution.
2. [D. Thomine, *Keplerian shear in ergodic theory*](https://ahl.centre-mersenne.org/item/10.5802/ahl.42.pdf), Annales Henri Lebesgue 3 (2020), 649–676. Section 3.3.1, Proposition 3.7, p. 661, treats the unit ball under Liouville measure. An ensuing remark states the applicability of a similar proof to ellipsoids. Theorem 3.9, pp. 662–663, concerns measures with a given base marginal on compact affine torus bundles. It permits singular initial data under its hypotheses. Passing to a specific point source requires an appropriate invariant family and checking its projection onto space.
3. [AIM problem 251 at the October 2026 revision](https://github.com/MColbrook/AIM/blob/8729eab98bafe409b66c5e39253bf56569a62327/problems/251-disk-wavefront-density.md), its [source-scope review](https://github.com/MColbrook/AIM/blob/8729eab98bafe409b66c5e39253bf56569a62327/research/solution_reviews/2026-10-15-active-prs/170-source-scope-review_90_114.md#aim-251) and [literature report](https://github.com/MColbrook/AIM/blob/8729eab98bafe409b66c5e39253bf56569a62327/research/literature_reports/2026-10-15-prior-resolutions.md#aim-251), reviewed 15 October 2026. They reconstruct the fixed-marginal reduction for a noncentral source in a round disk using disk chords and the impact parameter. The [Clopen record](https://clopen.solutions/OP-00515/) helped identify the historical problem. The archived AIM materials checked here do not give a point-source proof for all ellipsoids.
4. [P. H. Richter, A. Wittek, M. P. Kharlamov and A. P. Kharlamov, *Action Integrals for Ellipsoidal Billiards*](https://www.itp.uni-bremen.de/prichter/download/EllipsoidActions.pdf), Z. Naturforsch. A 50 (1995), 693–710. Equations (69)–(76) and Figure 9 in the authors' copy describe the two types of oblate motion and a separatrix meeting the focal circle. This is background for the signed cycles and focal-sphere case. The return-time formula in the supplement is derived directly from the reflection law.
5. [P. S. Casas and R. Ramírez-Ros, *The frequency map for billiards inside ellipsoids*](https://arxiv.org/pdf/1004.5499#page=44), Appendix A.7, pp. 44–45 of the arXiv version, equation (A.10). The regular simultaneous-collapse limit already gives arcsines for the rotation numbers of the billiard map. In the present argument physical-time frequencies require a further normalization, with angular components in repeated eigenspaces. The second-order argument addresses constant combinations after normalization.
6. [V. Dragović and M. Radnović, *Periodic ellipsoidal billiard trajectories and extremal polynomials*](https://arxiv.org/pdf/1804.02515#page=19), arXiv version 5, Theorem 5.4, p. 19. The theorem concerns injectivity of a frequency map on components of nondegenerate caustic parameters. The present proof establishes its own physical-time nonconstant-phase property directly.

Searches included combinations of “density of reflected wave fronts”, “density of wave fronts”, “Keplerian shear”, “ellipsoids”, “spheroids”, “focal circle”, “point source”, “Tabachnikov”, “marginal reduction” and “billiard frequency map”. I did not locate an earlier identical statement of the arbitrary-ellipsoid fixed-source result and the uniform lower bound for a positive fraction of directions. The cited classical separation and discrete rotation-number computations are prior work.

## Checksums for source identification

These SHA-256 values refer to the exact copies opened during the review. They are supplied for identification of the versions consulted. Live datasets can change.

| Copy | SHA-256 |
| --- | --- |
| Pinned catalogue | d057828f23a122b87c6f780db3ddabe434679defe29daa95336278add9d8505d |
| Accepted-contributions snapshot at 13:03 UTC | 1333ba892f6b8d0f9e2d4e60075550ecda4c23cb28ee276517c71867c202c552 |
| arXiv 2602.12896v1 PDF | 78de7f8fde9e8b637898830678c80da6f8973516d59a8c60730b95d5129a16f0 |
| Ferudun PDF | b9bca1e9f6be00167b77d770c69a32e6cbf80ca5163f7c793327c4572f375452 |
| Thomine PDF | f37b558cd929b1397a318dd1ed70b7c7e7f7cffb38d3de66ce5e195a5b6fc3bc |
| AIM 251 at commit 8729eab | c44f3b8bc2b16d8172283c5457890e7b1710f4592249c6d76903ccbe21038f3e |
| arXiv 1004.5499 PDF | 981510ba26bd3a150225a02bee7cf7bf8368270f9d2f193fccff75cc8cb33043 |
| arXiv 1804.02515 PDF | a0679009656df553fa92c6506106859c36b2f3c12794b50c5e862d1d572eea08 |
