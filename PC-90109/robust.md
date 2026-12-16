# Robustness to changes of the selected-output matrix

For the two devices below the entangled input from [Pioge, Cerf and Novo](https://arxiv.org/abs/2612.04308) still beats identical photons after **every** physical perturbation inside the stated radius. The separability bounds still hold at that same perturbed device. The perturbation can break the Fourier symmetry and change the rank. These radii bound the maximum absolute entrywise change of $H=V^*V$, with $0\preceq H'\preceq I$. They do not directly bound individual optical components or experimental sampling errors.

| Site count | $t$ | Radius | Excluded inputs for strict enhancement | Certified gap coefficient at center | Entangled gain at center |
|---|---|---|---|---|---|
|5|$2/3$|$1/8000$|All PPT mixtures|$1/1296$|$7/2592$|
|6|$1/2$|$1/500000$|Separable across the auxiliary vs ring cut|$1/100000$|$3/2500$|

Use the [five-site](five/five.md) and [six-site](six/proof.md) matrices with $q=n-1$, $D=\operatorname{diag}(\sqrt{1-t},1/\sqrt q,\dots,1/\sqrt q)$, and $\Delta=0$. At the center the baseline is $(1-t)q!(1+nt^q)/q^q$. The five-site vector in Eq. (28) achieves ratio $24/23$ and the six-site input of Section V achieves $20/19$ by Eq. (70). Subtracting the baseline gives the gains in the table.

Let $F(H)=\operatorname{per}(H) I-W(H)$, where $W$ denotes the weighted sum of permutation operators (called $M$ in the six-site proof). For any matrix of bounds $b_{ij}\ge |H_{ij}|$, if $\max |H'_{ij}-H_{ij}|\le e$, then
$$
\|F(H')-F(H)\|\le E(e)=
2\sum_{\pi\ne\mathrm{id}}\left(\prod_i (b_{i,\pi(i)}+e)-\prod_i b_{i,\pi(i)}\right).
$$
Indeed the identity term vanishes. For every other permutation the operator $I-U_\pi$ has norm at most two. Expand each product in powers of the entry changes and take absolute values of all terms containing at least one change.

Take the bounds in order of pole diagonal, pole-ring, ring diagonal, ring distance one, ring distance two. In units of $1/1000$ they are $(334,236,417,301,84)$ and $(500,224,300,250,133)$. They follow from the two column formulas using $2.236<\sqrt 5<2.237$ for the pentagon. [robust.py](robust.py) checks the entries and the strict inequality $E(e)<\text{gap coefficient}<\text{entangled gain}$ using rational arithmetic.

For five sites $F(H')-F(H)$ annihilates the symmetric subspace and is Hermitian. Its contribution in any state is bounded in absolute value by $E(e)\operatorname{tr}(\rho(I-P_{\rm sym}))$. Thus the PPT-mixture inequality holds with the gap coefficient reduced by $E(e)$. For six sites choose a basis fixing the pure auxiliary state to label zero in each product term across the cut. The all-zero word has zero slack and the orthogonal complement in that compression has slack at least the stated gap coefficient by the six-site proof. The same norm bound preserves positivity there, and convexity proves the assertion for mixtures. In both cases the negative expectation of the slack for the specified entangled state stays negative by the bound on the gain.

## Independent replay of the five-site PPT certificates

[regular.py](five/regular.py) reads the same columns and endpoints as the small verifier, and reconstructs every partially transposed matching from the tensor index equalities. It builds permutation weights directly from the four ring rows, representing a moving pole's two factors by one factor $t$. On the 120 distinct words, swapping labels 0 and 1 or labels 2 and 3 commutes with all site permutations. These commuting involutions generate free orbits of size four. Each of the four joint eigenspaces has a basis of 30 signed orbit sums of equal norm. The code applies the operator to each representative and projects output words with the corresponding two signs. This gives the matrix on the signed orbit basis. It checks the realified matrices by the integer characteristic polynomial criterion described in the six-site proof. There are 340 checks over the same 85 coefficient matrices. This replay avoids the small verifier's signed pair representations and its elimination routine.
