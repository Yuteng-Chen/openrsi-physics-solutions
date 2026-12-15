# Research log

All times are UTC on 15 December 2026. This AI-assisted work used OpenAI Codex (GPT-6). The accompanying record covers selected technical shell activity, with the original event times. It omits unrelated research, private metadata, third-party excerpts and some catalog output. It is not a full session export. The working paths in those records are historical. Use the README for the current check.

- 14:01–14:03. Screened the two catalogues and read the proposal and earlier discussion. Found that the original all-orders claim was already proved in Nilsson's manuscript linked from #483. Changed the target to dependence on trace distance as well as projective width.
- 14:04. Differentiated along the segment of density matrices. A scalar optimization suggested that the worst secant difference occurs at balanced endpoints. A folded exponential kernel gave strict monotonicity after optimizing the order. The initial search script used SciPy.
- 14:05. Added stability via compression of the two endpoint states and an imbalanced qubit family for sharpness of the exponent. An independent agent checked the derivative, optimization and near-equality steps. In the final estimate the weights are changed before compression.
- 14:07. Wrote up the argument with references to earlier results. The classical fixed-endpoint formula follows from Binette. The proposed joint dependence and quantum rigidity require separate arguments.
- 14:08–14:10. Tested symbolic identities and the numerical behavior for general pairs, sharp examples and near-optimal pairs. Checked recent public issue titles and documented the scope.

- 14:10–14:18. An additional group of [technical records](trace/qubit.jsonl) covers the proof review and the separate calculation of the qubit half-order envelope. The two additional symbolic tests are included in the verification output.
- Later on 15 December the [Lean supplement](lean/README.md) was added and replayed. Its 17 declarations cover algebraic components. The full matrix and optimization arguments are in the written proof.
