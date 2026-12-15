# Independent high-rank audit for PC-90066

Reviewed 15 December 2026 UTC. The stated exclusion is conditional on the computation, the group catalogue and the specified affine fitting family. I found no error in the mathematical reduction. The sampled part provides no exhaustive exclusion.

## Catalogue and spectra

The [SmallGrp manual, §1.1](https://gap-packages.github.io/smallgrp/doc/chap1_mj.html) covers the full order range. [catalogue.py](catalogue.py) independently enumerates abelian invariant factors, checks every associativity triple in the retained nonabelian multiplication tables and compares the combined per-order counts with [OEIS A000001](https://oeis.org/A000001/b000001.txt). The checker retains a SHA-256 digest of the reference counts for orders 2 through 108, encoded as unsigned big-endian 16-bit counts in order. All 199 abelian and 918 nonabelian inputs pass. The distinct isomorphism types of the archived nonabelian tables remain a catalogue assumption. Counts and the group axioms alone cannot prove pairwise nonisomorphism.

For a cyclic subgroup of order dividing the group order, every generator exponent lifts to a unit modulo the group order by the prime-power Chinese remainder theorem. Generators of a cyclic subgroup and all their conjugates therefore give exactly one rational conjugacy class. This independent construction recovers the rank counts 816, 276 and 25. For all 301 high-rank labels, counting ordered products at every group element verifies closure and all simultaneous eigenvalue equations, multiplicities and valencies against the supplied 194 tables. The normal integral graph characterization is valid since the central class sum acts by scalars on all complex irreducible representations, and equality of all these scalars determines the sum in the regular representation.

## Screen and integer decisions

For a nonempty regular graph, the cost lower bound obtained from Hölder is $ns^2/(s^2+k)$, which reaches $nu/(k+u)$ for $s^2\ge u$. The residual test uses only $1\le |s|\le7$ because $u\le\min(k,n-k)\le54$. In particular the positive degree shift cannot qualify. The CUDA score and comparison scales, signed lookup bounds, padded rows and seed assignments agree with this derivation. The recorded work comprises 29,560,930,304 exhaustive trials and 88,080,384 sampled trials. These include possible duplicate graphs.

For a proposed integer LP weight vector, $K$ is its constant eigenvalue and $-M$ bounds the other eigenvalues from below. The theta dual value is bounded by $nM/(K+M)$ and the code checks its comparison to the downward-rounded score using signed 128-bit products. The initial simplex search only proposes weights. A local replay of all 1,397,843 survivors using undefined-behavior sanitization reproduced zero unresolved cases, 543 positive shifts and eight controls. The compressed candidate logs and matching counts do not by themselves certify that the initial screen had no false negatives.

[screen24.cpp](screen24.cpp) independently uses eight-bit column blocks and tests shifts by scanning the actual eigenvalues. [compare.py](compare.py) checks worker assignments, sign counts and the complete hit multiset for the CPU subset. This covers every sampled trial and all masks of ranks 19–24, totaling 473,432,064 noncontrol trials and 432,242 matching mask-shift hits. Ranks 25–32 remain dependent on the GPU screen. See the [replay receipt](replay.log).

## Implementation caveat

The initially reviewed CUDA source, SHA-256 23a4ffa48c5a86d1df817760e691d9ed2327c189dc6510dd6391179f9d16266f, used unsigned 32-bit per-sign counters with a signed local index. The nominal rank-32 loop admits more than $2^{31}$ shift tests per sign. At such a hit count, conversion to a negative index would bypass the buffer guard. No such behavior was observed. A widened-counter replay with multiset comparison was requested for this implementation issue. This audit did not run a GPU.

**Resolution by the lead agent.** A fresh eight-device run with unsigned 64-bit counters and indices checked the number of visited masks on each table. All eight pass logs were byte-identical to the earlier logs. Sorting each worker’s hit records gave exact multiset equality with the earlier run. The replacement source and output are in [high](../../cayley/high/). The new source SHA-256 is 54589c562100269b036d75ff8d2aae4fde7f804aac07ed8af6ebafd8c613f9d4.

## Reproduction

Run the script with the path to a package root containing high/ and normal/. It requires Python 3 with NumPy, gzip and a C++17 compiler with 128-bit integers and undefined-behavior sanitizer support.

~~~sh
bash replay.sh ../../cayley
~~~
