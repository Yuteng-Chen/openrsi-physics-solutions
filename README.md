# Partial results for OpenRSI Physics

Yuteng Chen · Nanyang Technological University · [Yuteng-Chen](https://github.com/Yuteng-Chen)

These are AI-assisted partial and negative results for [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons). Each directory contains a manuscript, reproduction instructions, check outputs, a work log and a redacted development record. The numerical and Lean checks described here are local checks.

| Problem | Result offered for review | What remains open |
| --- | --- | --- |
| [PC-90043](PC-90043/README.md) | An explicit eleven-setting design and a certified interval from 0.00661222 to 0.006895 for the optimal minimum singular value. | The relative width is about 4.28%. The target is 0.1%. |
| [Problem 78](Problem-78/README.md) | A 556-term lower bound in every product basis for a hypothetical AME(8,4), extending the [544 bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/1025). | Existence and sharpness. The quantum implication uses post-freeze community results. |
| [PC-6521](PC-6521/README.md) | Eventual density of reflected wave fronts for generic sources in ellipsoids of every dimension at least two, including repeated axes. | General smooth strictly convex domains. |
| [PC-90064](PC-90064/README.md) | A rank-dependent observation window and exact equilibrium reconstruction for a class of hidden processes. | The unrestricted exact-to-robust implication. |
| [PC-90066](PC-90066/README.md) | A sharp order threshold of 112 for edge-pattern certificates on strongly regular base graphs. | The minimum order for unrestricted separation. |
| [PC-90058](PC-90058/README.md) | A sharp bound at fixed projective and trace distances, with equality and stability. | Optimization over all orders in the qubit interior. |

## Verification

In each directory, run `shasum -a 256 -c SHA256SUMS` before following its README. The PC-90043 verifier checks explicit certificates by exact arithmetic. For Problem 78, computer checks cover finite reductions and two Lean lemmas. For PC-6521 the mathematical argument is written out and the computations are auxiliary. Each manuscript identifies its prior work and scope.

## Development records

OpenAI Codex (GPT-6) with parallel agents carried out the search, drafting, coding and checks. The links below identify stages of the work in the preserved timestamped tool calls and outputs. They are topic-specific redacted excerpts. They omit private material, unrelated activity and some outputs, including third-party text. They are not full session exports. The final manuscripts supersede intermediate attempts. Use the maintained verification instructions instead of executing commands from the historical logs.

- **PC-90043** — [Work log](PC-90043/log.md) · [Record notes](PC-90043/trace/README.md) · [Events](PC-90043/trace/events.jsonl). Lines 1–20 cover prior work and the Einstein recurrence, 21–104 cover numerical optimization and early bounds, 105–178 explore relaxations and partial transposes, and 179–226 develop the joint certificate and checks. There are 113 command records and 113 output records. Concurrent commands can finish out of order.
- **Problem 78** — [Work log](Problem-78/log.md) · [Record notes](Problem-78/trace/README.md) · [Events](Problem-78/trace/events.jsonl). Lines 1–22 cover the earlier results, exploratory bounds and first draft, 23–55 develop the moment and matching arguments, 56–86 include the array search and complementary boxes, 87–95 develop the parity proof and independent checks, and 96–104 include assembly and Lean checks.
- **PC-6521** — [Work log](PC-6521/log.md) · [Record notes](PC-6521/trace/README.md) · [Events](PC-6521/trace/events.jsonl). Lines 1–28 cover sources and initial checks, 29–36 include the two-length and general arguments, and 37–54 cover additional references, tests and debugging. Later clarifications in Sections 4.2 and 6 of the [manuscript](PC-6521/ellipsoids.md) spell out the moving-center derivative and the change of variables for launch directions.

- **PC-90064** — [Work log](PC-90064/log.md) · [Record notes](PC-90064/trace/README.md) · [Events](PC-90064/trace/events.jsonl) · [Formal scope](PC-90064/lean/README.md).

- **PC-90066** — [Work log](PC-90066/log.md) · [Record notes](PC-90066/trace/README.md) · [Events](PC-90066/trace/events.jsonl) · [Formal scope](PC-90066/lean/README.md).

- **PC-90058** — [Work log](PC-90058/log.md) · [Record notes](PC-90058/trace/README.md) · [Events](PC-90058/trace/events.jsonl) · [Formal scope](PC-90058/lean/README.md).
