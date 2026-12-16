# Optimal entanglement-enhanced bunching in Fourier interferometers with one auxiliary photon

**Solver submission by Yuteng Chen** · Nanyang Technological University · 16 December 2026

[Read the technical note](paper.pdf) · [LaTeX source](paper.tex) · [Verification output](replay.log) · [Research log](log.md) · [AI trajectory](trace/README.md)

Yuteng Chen selected the problem and requested checks of the proofs and prior work. OpenAI Codex agents using GPT-6 developed the proofs, reviewed the literature, wrote and ran the verification code, and drafted this note.

## What is proved

For the interferometers in [Pioge, Cerf and Novo, Section V](https://arxiv.org/pdf/2612.04308v1#page=12), take one photon in each of $q$ ring inputs and one in the auxiliary input. Count all events with every photon in the two specified outputs. With transmittance fixed, divide the best probability over internal states by the probability for identical photons at that same transmittance. Then optimize the ratio over transmittance.

1. The full acceptance spectrum, including multiplicities and zeros, gives an exact finite maximum for each $q$. The optimum with arbitrary finite internal dimension is attained with two levels. It is asymptotic to $q/(e\log q)$. With just one level the ratio is always one.
2. Beginning at **six photons**, the optimum strictly exceeds the optimum over the entire sector with two vertically polarized photons. This answers the question following Eq. (73) in the negative. At six photons a [three-H, three-V state](six/fock6.md) attains $3^{1/5}$ against the two-V optimum $(4/3)^{1/5}$.
3. For [Physics Commons PC-90109](https://github.com/OpenRSI-Foundation/physics-commons/issues/1237), Section 6 of the paper is a **partial result**. For the five- and six-site Fourier families, including arbitrary diagonal congruence and nonnegative diagonal additions, no internal product input enhances the probability. This also excludes any state separable across the auxiliary versus ring cut. In particular, the six-photon entangled example cannot serve as a product-state counterexample.

[Schubr, Theorem 11.6](https://research.luminaryoddities.org/LO-2026-0216/v/1/files/Permanent_On_Top_Vertex_Cover_Cycles_Girth_Circulants.pdf#page=40) gives the exact ring spectrum before the auxiliary input is added. We use that result explicitly. The [ring-to-auxiliary check](schubr.py) recomputes all 87,025 nonconstant coefficients for $2\le q\le100$ from Eq. (11b) and the additional-site projection. Schubr's octahedral six-site example attains $7/5$ on another device.

The proof first resolves the action of permutations on subset spaces. Ring rotation separates their spectral contributions. Exact projection norms give the closed form, after which each term has a single-variable maximum. This optimization concerns a specific device family. It does not determine the smallest photon number for arbitrary interferometers with product inputs or the optimum among all rank-two matrices.

## What to check

| Question | Argument | Cross-check |
|---|---|---|
| Where do the spectrum and multiplicities come from? | [Closed form](closed.md) and [multiplicities](proof/audit.md) | [Complementary permanent traces](proof/trace_audit.py) recover 428 branch coefficients |
| Can the spectrum be recovered without the finite sum identity? | [Triangular recurrence](spectrum.md) | [Comparison](compare.py) of 87,021 nonconstant coefficients for $4\le q\le100$ |
| Does the optical normalization agree? | [Direct Fock calculation](direct/README.md) | [Exact outgoing Gram checks](direct/fock_gram.py) in 61 occupation sectors, plus [six-site integer block check](six/blocks6.py) |
| Why is the separation strict? | [All sizes from six photons](direct/separation.md) | The final loop of the Fock check compares rational peak powers for $5\le q\le19$ |
| Which product inputs are excluded? | [Five sites](five/five.md), [six sites](six/proof.md) | Integer coefficient certificates on all transmittance intervals |
| What else is included? | [Perturbation bounds](robust.md) and a [five-site PPT-mixture witness](five/five.md) | [Rational radii](robust.py) and [regular representation replay](five/regular.py) |

The all-size spectral proof is analytic. The separation proof includes elementary finite comparisons. The continuum product bounds use exact computer-assisted certificates. All numerical decimals in the scripts are for display. These are local checks, independent of the Physics Commons intake. The listed problem has expert review and no official executable checker.

## Reproduction

From this directory, with Python 3.11 or newer, NumPy and python-flint installed, run the commands below. The recorded run used Python 3.12.16, NumPy 2.5.5 and python-flint 0.9.0. Leave assertions enabled. No GPU, solver or network access is needed for verification.

~~~sh
shasum -a 256 -c SHA256SUMS
bash verify.sh
~~~

The final line should say **PASS offline mathematical checks**. Use an absolute interpreter path in the PYTHON environment variable to choose a different interpreter. For the closed formula, finite separation and independent multiplicity checks alone, the following commands use only the Python standard library.

~~~sh
python3 -B check_closed.py
python3 -B compare.py
python3 -B direct/fock_gram.py
python3 -B proof/trace_audit.py
python3 -B six/fock6.py
~~~

To recompile the manuscript separately, run **tectonic paper.tex** in a copy of this folder. The typesetter may need to fetch TeX packages on first use.

## Attribution and scope

See the [prior-art report](PRIOR_ART.md) for the sources examined and search limitations. [Tran](https://files.ele-math.com/articles/mia-25-01.pdf#page=13) already treated the five-site spectrum. [Zhang and Cui, #1294](https://github.com/OpenRSI-Foundation/physics-commons/issues/1294) give product exclusions for spatial families built from orthogonal pairs. Our unperturbed matrices at $0<t<1$ have no zero off-diagonal entries. Section 6 addresses the relationship precisely. We make no claim of being the first to obtain unbounded enhancement on general devices.

OpenAI Codex agents developed the proof, implementation and manuscript and performed additional audits within the same system. [Research record and limitations](trace/README.md). External peer review and any Physics Commons grade are separate processes. Original text and data are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Third-party works retain their own terms.
