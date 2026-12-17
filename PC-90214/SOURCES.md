# Sources and scope

## Mathematical inputs

1. Xinglang Zhang and Zhiqing Cui, [problem proposal #2211](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211) and [Physics Commons entry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90214). These set the activity domain, the definition of a density and the large-circumference quantifier.
2. Their [canonical reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/reduction.md) gives the independent word basis, transformed commutator, replacement table, equal-flip exclusions and the fixed-range algebraic dichotomy. In particular, transcendental exclusion follows from their dichotomy once one excludes the positive axis at every range.
3. Their [range-eight argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/finite.md) and [code and data](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/a273f64d40f29fd4430cf1324846f724d16511a8/square) supply the base cases. [get_base.py](get_base.py) lists the exact seven filenames and SHA-256 digests. The upstream files are retrieved separately at that revision.

## Comparison and search limits

The public [contribution list](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) and the repository issue search on 17 December 2026 revealed no previous accepted solution for this problem. The issue accepting the question concerns the proposal. Indexing delays, unindexed research and parallel work remain possible.

The research search included additive charges, transfer matrices, hard squares, local conservation laws and positive activity. [Ortega and Peña-Ancavil, Theorem B](https://arxiv.org/pdf/2611.06780#page=2) addresses analytic Yang–Baxter families in two face-weight descriptions. Their [small-circumference checks](https://github.com/gabrielortegaproyectos/hard-square-yang-baxter-obstruction/blob/3c313e93c44aba26b2c014addfee2acd2647be22/docs/simulations/commuting-small-n.md) address transfer matrices constructed from face weights. [Assis et al.](https://arxiv.org/abs/1406.5566) study partition zeros and transfer spectra. The present theorem concerns projected sums of translates at all sufficiently large circumferences. The bound 42 is a support length of the density. It is independent of the circumference cutoff in a fixed-width computation. No general statement about integrability or absolute priority is claimed.
