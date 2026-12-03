# Independent algebra audit of the compact Sp identity circuit

This note concerns only generic identities and the already known Sp3
controls. It computes no new-rank sector, candidate or lift.

## Path reversal and auxiliary signs

For the existing adjoint convention `A^T=-J A J^-1`, an ordered homogeneous
path satisfies

\[
(A_1\cdots A_\ell J^{-1})^T
=(-1)^{\ell+1+\sum_{i<j}|A_i||A_j|}
 A_\ell\cdots A_1J^{-1}.
\]

Its antisymmetric part is therefore exactly

\[
\frac{A_1\cdots A_\ell+
(-1)^{\ell+\sum_{i<j}|A_i||A_j|}A_\ell\cdots A_1}{2}J^{-1}.
\]

This verifies `path_block`. Giving each existing auxiliary marker `t_i`
the parity of its block `B_i` makes `t_i B_i` even. The Pfaffian ratio and
ordinary trace logarithm are then equal over a commutative even ring:

\[
\frac{\operatorname{Pf}(J^{-1}+\sum_i t_iB_iJ^{-1})}
{\operatorname{Pf}(J^{-1})}
=\exp\left(\frac12\operatorname{Tr}\log(1+\sum_i t_iB_i)\right).
\]

Moving every marker to the left of every block produces
`(-1)^(sum_{i<j}|Bi||Bj|)`; ordering the odd markers produces their
additional inversion sign. These are precisely `common_sign` and
`inversion` in each logarithmic cycle. Multiplying two marker subsets
requires both block-marker crossing and marker-ordering signs, as in
`auxiliary_sign`. The exponential's subset recurrence selects the block
containing the least marker and hence enumerates each set partition once.

## Exact endpoint normalization

Use the standard matching-sum Pfaffian and order the endpoint contractions
by path index. The contraction of the `2N+2`-slot Pfaffian relation with
`(B_i J^-1)^(a_(2i-1),a_(2i))` equals

\[
(-1)^{N+1+\sum_{i<j}|B_i||B_j|}\,2^{N+1}
[t_1\cdots t_{N+1}]
\exp\left(\frac12\operatorname{Tr}\log(1+\sum_i t_iB_i)\right).
\]

For one path the raw contraction is `-Tr(B1)`, while the coefficient is
`Tr(B1)/2`. For two paths the raw contraction is
`Tr(B1)Tr(B2)-2Tr(B1 B2)`; coefficient extraction supplies the stated
odd-marker sign and the factor 1/4. If p blocks are identical `phi^2`,
their fully polarized coefficient is p! times the coefficient of `z^p`.

The implementation normalizes the final **relation-span coordinates** by
their first nonzero coefficient. Nonzero common endpoint factors, path
permutation signs and the scalar p! therefore do not alter that span.
They cannot be omitted when claiming equality to a literal unnormalized
Pfaffian contraction. No normalization of native traces or Q is involved.

## The pure-four insertion

With the existing `E(z)=exp(Tr log(1+z phi^2)/2)`, direct multiplication gives

\[
E(z)\frac12\operatorname{Tr}((1+z\phi^2)^{-1}\phi^4)
=\frac{E_1E(z)-E'(z)}{z}.
\]

Thus its coefficient of `z^s` is exactly
`E1 E_(s+1)-(s+2) E_(s+2)`. Differentiating the resolvent in the `phi^4`
direction gives `-(1+z phi^2)^-1 phi^4 (1+z phi^2)^-1`; its coefficient
of `z^a` is `-(-1)^a(a+1) phi^(2a+4)`. Both scalar and marked resolvent
variations are implemented in `pfaffian_coefficient` with these factors.

## Completeness and its limit

The underlying symplectic vector-invariant theorem identifies the invariant
coordinate ring with the skew Gram-matrix ring modulo the Pfaffians of
size `2N+2`; a primary proof is Hashimoto, *Another proof of theorems of
De Concini and Procesi*, §5, Theorem 5.1, with its explicit Pfaffian ideal:
[primary paper](https://www.math.nagoya-u.ac.jp/~hasimoto/paper/dp4.pdf).

The characteristic-zero symmetric-pair projection commutes with evaluation.
Selecting both slots from one adjoint pair kills that projected generator.
Surviving generators at length `2N+2+k` therefore have endpoint paths and
cycles on precisely k unselected vertices. For k=2 all two-letter cycles
`Tr(A B)` must be included, not merely the pure scalar cycle. The current
`complementary_graphs` does include them. Reversing a path changes only a
common sign; sorting marked path blocks likewise preserves the complete
generator span. External repeated-letter polarizations remain graded.

This proves the generator description after the stated SFT input. It does
not prove independent generators, complete syzygies, a quantum Ward map or
polynomial complexity for a full cohomology solver. Those further claims
require their own exact calculation and resource proof.
