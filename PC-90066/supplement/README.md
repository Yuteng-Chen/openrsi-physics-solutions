# PC-90066 · Two restricted exclusions

Yuteng Chen · Nanyang Technological University · [Yuteng-Chen](https://github.com/Yuteng-Chen) · Solver

Supplement to [#1112](https://github.com/OpenRSI-Foundation/physics-commons/issues/1112) for [PC-90066](https://github.com/OpenRSI-Foundation/physics-commons/issues/1012). Both results concern limitations of the trace square-root criterion in [Li, Proposition 9](https://arxiv.org/abs/2612.15316v1). Neither changes the unrestricted minimum-order bounds.

## Results

1. **An explicit neighborhood.** On every 108-vertex four-deletion graph from the 112-point quadric, the trace square-root sum increases strictly at positive Frobenius distance at most 3/4 from the diagonal-unitary orbit of the canonical fit. This holds for scalar Hermitian fits with unit diagonal on one copy. It quantifies part of the [previous local result](../tangent/rigidity.md). See [proof](radius/proof.md) and [integer cross-check](review/radius/README.md).
2. **Integral normal Cayley graphs.** For groups of orders 2 through 108 with at most 18 rational conjugacy classes (816 catalogue types), no real fit constant on each class beats theta on any union of nonidentity classes. For 19–32 classes (276 further types), the computation covers all such graphs with every real affine fit of the form $I-tA$. For the remaining 25 types only selected masks were tested. See [proof and computation](cayley/method.md), [data guide](cayley/README.md), [small-table audit](review/low/README.md) and [affine audit](review/high/audit.md).

The [community review #1130](https://github.com/OpenRSI-Foundation/physics-commons/issues/1130) by Xinglang Zhang and Zhiqing Cui addresses two claims of the original submission. Their independent quintic calculation sharpens the original baseline. This supplement uses only the original bound and makes no claim to their improvement. The new results were checked separately by Codex agents and remain open to external review.

## Reproduction

Use a checkout of the repository at the linked commit. The original proof, dual data and orbit code in the parent directory are dependencies. From this folder run the following with assertions enabled, Python 3.10 or later, NumPy, SciPy, SymPy, Bash, gzip, shasum, and a C++17 compiler with 128-bit integers.

```sh
shasum -a 256 -c SHA256SUMS
bash verify.sh
```

The [offline run](replay.log) rechecks the old deletion certificates, both radius calculations, low-rank tables, all guarded exceptions, all 1,397,843 affine LP survivors and the independent CPU subset. It does not regenerate the complete CUDA search. GPU commands are given in [the data guide](cayley/README.md). The independent CPU subset repeats all affine masks for 19–24 classes and all sampled trials, 473,432,064 trials in total. For 25–32 classes the screen relies on CUDA. Catalogued group types rely on GAP. No Lean formalization of these two additions is claimed.

## Research record

OpenAI Codex (GPT-6) developed the arguments, code and materials. Three additional Codex agents reviewed separate portions. See the [work log and references](log.md), [redacted tool excerpts](trace/events.jsonl) and [record scope](trace/README.md). The intended submission category remains negative result. The original contribution terms and attribution apply. Third-party inputs retain their original attribution and terms.
