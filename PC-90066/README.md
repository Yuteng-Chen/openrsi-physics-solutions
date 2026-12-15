# PC-90066 • A sharp threshold for a restricted class

**Main addition.** On strongly regular base graphs the first possible order for an edge-pattern certificate beating theta is exactly 112. This includes arbitrary strong powers, matrix coefficients and every finite Schatten parameter at least one. Read the [threshold theorem](srg/theorem.md), the [integer verification](srg/verify_srg.py) and the [independent interval check](srg/second.py). The known 112-vertex example is due to prior work. The global minimum over unrestricted graphs and certificates is still open.

Two further tests address departures from the highly symmetric setting. The [local rigidity proof](tangent/rigidity.md) permits independent edge blocks near the canonical fit on all four-deletion graphs. The [product scheme search](search/method.md) checks a separate class on at most 108 vertices. The proofs use the definitions and stack argument below.

## Earlier four-deletion obstruction

This is a **negative result**. It excludes the certificates in [the proof](proof.md) on all 108-vertex induced subgraphs of the elliptic quadric, for arbitrary powers and finite Schatten parameters at least one. The minimum order remains open. The result does not exclude certificates with different blocks on different individual edges.

Run `python3 verify.py` in this folder with assertions enabled. The check uses Python's standard library and exact integer arithmetic. It verifies every deletion by finite-field symmetry, checks a positive definite matrix for each rooted representative and verifies the rational comparisons in the proof. Expected output is in [verification.txt](verification.txt). The optional `produce.py` reconstructs approximate dual candidates using NumPy, SciPy, CVXPY and SCS. Those approximations only guide the search. The supplied integer weights in `dual.json` are sufficient for the separate exact check.

Read [the work log](log.md) for sources, development and limits. The submission classification is a negative result under the solution template. No project checker was provided.

## Lean verification

The [formalization guide](lean/README.md) describes the proved components and remaining assumptions. The [replay log](lean/run.log) records the Lean 4.35.0 kernel checks. This is a partial formalization.

## Technical record

[Redacted command excerpts](trace/events.jsonl) and [scope](trace/README.md) accompany the work log. The revised exponent argument in the manuscript supersedes the early draft recorded there. OpenAI Codex developed the proof and the code. The arithmetic verifiers and Lean files are supplementary checks.
