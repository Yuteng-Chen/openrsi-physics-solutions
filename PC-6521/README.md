# PC-6521 · Reflected wave fronts in ellipsoids

**Proposed partial result for independent mathematical review.** The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-006521) asks about all smooth strictly convex domains. This submission treats every ellipsoid in dimension at least two, with any axis lengths and multiplicities.

## Main result

For a fixed ellipsoid let $E_*$ be the set of interior points whose projections onto all principal eigenspaces are nonzero. It is open, dense and of full volume. The unit-speed specular front from each such point eventually meets every target ball at every sufficiently late time. The covering radius tends to zero uniformly when the source ranges over a compact subset of $E_*$.

More precisely, for any such compact source set and any fixed target radius $\varepsilon>0$, a positive fraction of uniformly distributed launch directions reaches each target ball of radius $\varepsilon$ at every sufficiently late time. The lower bound and the time threshold are uniform in both the source set and the target center throughout the closed ellipsoid.

Read [ellipsoids.md](ellipsoids.md) for the standalone proof. Sections 1–3 construct the trajectories and the physical-time torus coordinates. Section 4 uses limits and first and second variations of the physical frequencies. Section 5 proves the density theorem. Section 6 recovers the launch parameters from the initial velocity to prove the surface-measure bound.

## Two distinct semiaxis lengths

A separate [direct coordinate proof](proof.md) gives the generic-source theorem for ellipsoids with two distinct lengths. Its [supplement](all_sources.md) classifies all sources in this case, in dimension at least three. If the long semiaxis has multiplicity at least two, every source works. If the long semiaxis is simple, the only exceptions are the two foci on that axis. The supplement uses an explicit return map on the focal sphere and includes proofs of the planar ingredients. The surface-measure bound above is asserted on compact subsets of $E_*$.

## Checks and reproduction

The proof is mathematical. The [official catalogue](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/73971ce4374fd506aef1baf4988cc5a035c843af/data/commons_founding.json) lists a scoped Lean target for the full affirmative conjecture. This package makes a special-case claim and requests mathematical review. There is no official checker verdict and no submitted proof of the full Lean target.

From this directory run these commands with Python 3.10 or later. The scripts use only the standard library.

~~~sh
python3 -I -B verify_general.py
python3 -I -B verify.py
~~~

- [verify_general.py](verify_general.py) uses exact rational examples for the metric, Hamiltonian and interpolation identities. It then traces Cartesian rays by direct line intersection and reflection. Independent inversion of the observed positions and velocities tests the predicted physical torus phases after up to 27 reflections. It also tests the limiting frequency formulas, the two variations and the recovery of launch parameters.
- [verify.py](verify.py) checks polynomial identities for the two-length calculation. It compares integrations of the separated equations with direct Cartesian reflection, tests the quadratic expansions and checks 105 forward and reversed returns to the focal sphere.
- [check_output.txt](check_output.txt) records the auxiliary output. Roundoff in the last digits can vary across platforms. The numerical tolerances and fixed cases are recorded in the scripts. Finite trajectories alone cannot establish the asymptotic assertions.

The [source notes](source_checks.md) identify earlier results, their scope and the catalogue and submission checks. The [work log](log.md) describes the development and an error corrected in the auxiliary program. This is AI-assisted work. Neither acceptance nor priority is assumed.
