# Fresh literal four-cubic terminal candidates

This is a finite candidate family in the existing native F4 convention. It
does not assert that this family spans the 704-dimensional terminal space.
No finite-colour candidate value or historical selected row is used to choose
the recipes.

## Original vertices and contractions

The cubic is the unmodified public `cubic.json` at commit
`c778cd7c3ceb72ad8082d791b2aee5f0df082164`, path
`algorithms/dual_singlets_20261118/f4/j36_source/focused_powers/rational_section/cubic.json`,
SHA-256 `03ad3705cc69c129c53b4c6b2e43891e910b2c619a7f6a9bf24070b821937221`.
The metric and all 52 native matrices are the full input in
`f4_resume_20261204/native26.json.gz`, SHA-256
`49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0`.
The graph uses only this original cubic, this original inverse metric, the
full native matrices, and their literal commutators.

Each half starts from two cubic vertices joined by one inverse-metric edge.
Its four free lower indices have entries

\[
\sum_{m,n=0}^{25} c_{abm}(h^{-1})^{mn}c_{ncd}.
\]

The right half uses the same tensor with all four free indices raised by
the original inverse metric. The four free left indices are contracted
with four free right indices in the explicitly recorded join permutation.
All four cubic vertices and all six metric edges carry coefficient one.
The metadata value `k=28/3` in the original cubic file is not used as a
divisor. No existing cochain is rescaled or reinterpreted. There is no
decomposition into colour channels or selection of an irreducible summand.

`verify_inputs.py` checks the entire cubic's permutation symmetry, its
invariance under every original native generator, the metric's invariance,
and the exact inverse metric over the rational numbers. It imports none
of the historical tensor-construction or selected-row modules.

## Half patterns and the original epsilon convention

Each half records three end axes and three middle axes, all in `0,1,2,3`.
The end axes are distinct; the last two are in increasing order. There are
`4*3=12` such end patterns. The middle axes are nondecreasing and may repeat;
there are `binomial(6,3)=20` such triples. All **240** resulting patterns
are retained as open tensors. No symmetry quotient of the corner tensor is
used to discard or identify an open half.

For each `i<j` in `0,1,2,3`, let `k,l` be the two remaining labels. Apply
the native commutator `[X_i,X_j]` to the first end axis, `X_k` to the second,
and `X_l` to the third. Add this term with the sign of `(i,j,k,l)`, and add
the term with `k,l` exchanged with the opposite sign. This is exactly the
original twelve-term pairwise epsilon-four convention for an antisymmetric
native second jet. It has no additional factor of two or one-half.

Next sum over all six permutations of `0,1,2`, applying the three matrices
in that order to the three recorded middle axes, with the permutation sign.
The complete half has one commutator and five ordinary first-jet matrices.
Its degree in first jets is seven. The two halves therefore have total
degree fourteen and native highest weight `(4,4,4,2)`: each epsilon-four
uses each of the four labels once, and each epsilon-three uses labels
`0,1,2` once. Alternating column heights are the original `(4,4,3,3)`.

The original scalar alternations are already highest weight under the
flavour raising operations: each attempted replacement repeats a label in
one alternating column. The full cubic/metric invariance makes the closed
network gauge invariant. These are exact polynomial statements; no sampled
zero is used to establish membership in the native space.

## Transposes, edge words and exact classical preimages

On the lower left tensor, apply the transpose of each native operator.
In particular, form `[X_i,X_j]` first and then transpose it. Recomputing the
commutator from `X_i^T,X_j^T` would give its negative. On the upper right
tensor, apply the native operators themselves.

The explicit graph-word generator retains this rule. A left arm's matrix
word follows the chronological order of its operator applications. A right
arm's word reverses the order of operator **blocks**, while retaining the
two letters inside each already expanded commutator. Left arm `r` joins
right arm `join[r]`; the edge word is the left word followed by that right
word and the original inverse metric. This specification also gives a
direct scalar contraction independent of any future tensor-cache method.

Every terminal candidate has an exact one-second-jet predecessor: replace
only its left commutator by the original `Y_ij`. The predecessor contains
one odd second jet and twelve even first jets. The original native identity

\[
Q_0Y_{ij}=X_iX_j-X_jX_i,\qquad Q_0X_i=0
\]

maps it to the stated terminal candidate with coefficient one. There is
only one odd letter, so moving the differential past the other even
letters supplies no additional sign. `symbolic-controls.json` checks this
equality on complete free edge-word expansions for four predetermined
recipes, before any colour contraction. The input normalization, epsilon
coefficients and primitive representative conventions remain unchanged.

## Finite candidate bank and later numerical obligations

The bank has **4096** deterministic recipes, seed **202612047701**. Every
left half appears in successive cycles; the join permutation rotates
between cycles; right halves are sampled independently from the explicit
240-pattern list. All 24 join permutations occur. Duplicate identical
triples of left half, right half and join are rejected, but no evaluated
dependence is used in generation. The family restricts words to the four
joining arms and makes no completeness assertion about all four-cubic
graphs or all native invariants.

No finite-colour network candidate is evaluated by this packet. A future
production trial must freeze the validated evaluator and resource limits
before evaluating this bank. It must retain all **208** derivatives of
each terminal candidate, or another complete, separately justified native
coordinate frame. Differentiating a commutator uses all four terms

\[
\delta[X_i,X_j]
=\delta X_i X_j+X_i\delta X_j-\delta X_jX_i-X_j\delta X_i.
\]

All fourteen first-jet occurrences must therefore be retained. Euler degree
fourteen, all native gauge constraints and all flavour conditions provide
controls. An independent scalar differentiation route must check the
decisive native output. The same 52 input coefficients and original metric
are used at every point. Any later rank claim requires its full minor and
independent reconstruction; the present bank alone earns no score.
