# Work log for the ellipsoid submission

All times on 15 December 2026, UTC. This is a selective technical work log compiled from timestamped working records. It is not a full AI trajectory. It contains only material relevant to PC-6521. The linked [source checks](source_checks.md) document the versions and prior-work boundaries.

| Time | Work and findings |
| --- | --- |
| 12:28–12:29 | Downloaded the official founding catalogue, accepted contributions and public GitHub issue titles and bodies. The catalogue entry PC-006521 lists the full conjecture as the scope of a Lean milestone. |
| 12:35–12:37 | Opened Tabachnikov's question in the billiards compilation and Ferudun's proof for balls and planar ellipses. Checked Thomine's published statements. Distinguished the generic-source question from the different generic-planar-table question PC-1605. |
| 12:37–12:42 | Derived the result for two distinct squared semiaxis lengths. Reduced by block symmetry, separated the signed coordinates and two azimuths, then computed the physical frequencies as the polar interval shrinks. Wrote the initial proof in proof.md. The arcsine power series supplies an invertible Vandermonde system. |
| 12:40–12:43 | Scanned prior issues and accepted contributions for the problem number, article identifiers and relevant phrases. No matching earlier submission was located in that snapshot. The current AIM catalogue did not identify the historical disk entry. |
| 12:44–12:46 | Wrote and ran the first version of verify.py. Compared separated equations against Cartesian reflection at 84 observed positions. Maximum position error was approximately 5.57 × 10⁻¹³. Tested the three limiting frequency vectors for nine parameter choices. |
| 12:47–12:48 | Used the Clopen entry and the October 2026 GitHub history of AIM to locate the archived disk problem and its two supporting reports. Confirmed their disk-specific scope. |
| 12:48–12:52 | Extended the two-length analysis to sources with zero projections. The first limit alone leaves possible constant combinations in the signed radial regime. Computed second-order terms in the width of the polar interval. Derived the focal-sphere one-reflection map and its inverse directly in Cartesian coordinates. Wrote all_sources.md and added compact-source uniformity to proof.md. |
| 12:52–12:54 | Checked Richter and collaborators' separation and focal-circle discussion in the authors' PDF through a web reader after a local download failed. Expanded verify.py to six regimes, velocity comparisons, 105 focal returns and reversals, and second-order tests. |
| 12:55–12:59 | Generalized from two lengths to an arbitrary number of confocal coordinates. Used one signed crossing for each scalar block and one free azimuth for each reduced two-dimensional block. Wrote ellipsoids.md. A moment matrix gives absolute frequencies in physical time. The first-order singleton variation and the second-order calculation for a single remaining interval resolve the simple-shortest-axis case. |
| 12:59–13:00 | Located and opened Casas and Ramírez-Ros, Appendix A.7, and Dragović and Radnović, Theorem 5.4. Added credit for earlier rotation-number limits and the frequency-map literature. |
| 13:00–13:02 | Wrote verify_general.py. The first inverse-phase test showed errors of exactly half a turn on scalar blocks. The auxiliary inversion had indexed the negative sheet identically for ascending and descending legs. The correct sign change occurs at the upper endpoint, as in Section 2 of the manuscript. Correcting the inverse program reduced the maximum angle error to 3.870 × 10⁻¹¹ radians across 120 directly traced states. The exact rational checks and collapse tests also passed. |
| 13:02–13:04 | Added the uniform direction-measure corollary suggested during review. Interpolate the polynomial F from samples at the confocal roots and the squared semiaxes, then recover the transverse orientations. Added a numerical inverse test for six dimension patterns, including original blocks of dimension greater than two. The maximum scaled error was 1.505 × 10⁻¹⁴. |
| 13:03–13:04 | Rechecked 749 accepted solutions and queried the public GitHub issue search for the problem label. No matching prior solution was found. |
| 13:04–13:06 | Prepared source notes, reproduction instructions and the captured auxiliary outputs. |

## Reproduction

The final test commands from this directory were

~~~sh
python3 --version
python3 -I -B verify_general.py
python3 -I -B verify.py
~~~

The environment used Python 3.12.16. The scripts are deterministic and require no third-party packages or external data. The full output is in [check_output.txt](check_output.txt). These are checks on selected identities, formulas and trajectories. The assertions for all sufficiently late times are proved in the mathematical text. There is no official Lean verdict for this submission.

For the source audit, public records were downloaded with curl and read using a web reader and local Python PDF extraction with PyMuPDF. The GitHub title and body scan covered open and closed items. It used case-insensitive variants of the PC label, the article identifiers and subject phrases listed in [source_checks.md](source_checks.md). No unpublished source or gated answer material was used.

## Additional audit

- 13:00–13:04 UTC. A separate mathematical review checked the absolute-time signs, separated residues, collapse limits and the quadratic terms in the proof. The launch-measure corollary was added using interpolation of the invariant polynomial and smooth recovery of the initial velocity.
- 13:20–13:23 UTC. A further independent read checked the compact-uniform quantifiers and the signed crossings. Added the elementary chord-discriminant argument for all initial velocities. The primary agent reran both numerical checks. The [selected activity excerpt](trace/README.md) retains the failed negative-sheet test, subsequent diagnostic and fix. No official checker result is asserted.
