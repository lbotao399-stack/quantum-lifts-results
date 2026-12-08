# Complete native first-jet opening in the terminal space

The letters, 52 native generators, 26-dimensional representation and fourteen
labelled Taylor slots are those of `literal_trace.py`. The four epsilon
columns have heights `(4,4,3,3)`. This file introduces no change of normalization.
Every input to the opening is an actual ordered product of traces with fourteen
even first-jet occurrences. It does not assert that such a trace bank spans
the complete 704-dimensional invariant space.

## Differentiate every occurrence

Replace one native first-jet coordinate by itself plus an independent
first-order increment. The derivative of an ordered trace is the sum of
fourteen contributions, distributed over its trace factors. In each
contribution, put the selected occurrence last by ordinary cyclicity and
multiply by the original spectator traces. The resulting coefficient is
the native trace pairing of the selected generator with the matrix product
of all remaining occurrences.

All fourteen terms are retained, including repeated occurrences of the same
native first jet. Every occurrence belongs to its original labelled epsilon
column. `validate_recipe` recomputes the permutation phase when the trace is
rotated; `splits` assigns every epsilon label to its marked or spectator
factor; `extensions` assigns the opened occurrence its native first-jet
label. Summing those finite alternating sums gives four coefficient matrices.
Contraction with all 52 native generators gives exactly 208 native coordinate
derivatives. No coefficient is divided by fourteen.

All coefficient matrices and all first jets in this sector are even. Trace
rotation and changing the order of scalar trace factors introduce no exterior
sign. The only signs in the construction are the original epsilon signs.
The four-by-52 array is the full derivative of the same polynomial, not a
projection of its native colour input.

## Exact algebraic controls

Each term contains exactly fourteen first jets. Multiplying each coordinate
derivative by its original coordinate and summing therefore counts each
original term fourteen times. This proves the Euler identity as a polynomial
identity before evaluation.

Labels 0, 1 and 2 occur in all four epsilon columns; label 3 occurs in the two
height-four columns. The four separate Euler degrees are consequently
`(4,4,4,2)`, whose sum is fourteen. The derivative under replacement of one
first jet by another vanishes for the six ordered off-diagonal replacements
among labels 0, 1 and 2, and for the three replacements of label 3 by one of
those labels. In each term the replacement repeats a label in an alternating
column. These nine identities and the four homogeneity identities are checked
directly against the returned coordinate array.

For each of the 52 native infinitesimal gauge generators, change all four
first jets by their commutators with that generator. Within any trace the
derivative telescopes to the trace of a commutator and vanishes. The product
rule proves the same identity for every trace product. The implementation
checks all 52 resulting tangent contractions. Also, the original classical
differential vanishes on every first jet, so it vanishes on every terminal
recipe without imposing an evaluated zero-polynomial inference.

## Independent literal differentiation

The scalar reference receives its original first-jet matrices. For one
coordinate only, its jet is augmented by the corresponding native generator
times one square-zero first-order parameter. Extracting that parameter's
coefficient differentiates the original scalar evaluator directly. With only
one parameter and all remaining coefficients even, this is precisely the
ordinary dual-number algebra; no physical odd jet has been substituted for an
even first jet. This second method does not rotate or open a trace. It reuses
the pinned native generators and original epsilon recursion, which is stated
as a shared dependency rather than an independent reconstruction of F4.

The frozen validation compares every one of the 208 entries in every
registered case, plus the original scalar source. Finite comparisons check
the implementation. The termwise argument above supplies the exact
polynomial statement.

## Arithmetic, invariants and complete-frame limits

All matrices are reduced modulo the registered prime after every operation.
Matrix products have absolute contraction bound `26*(p-1)^2 < 2^63`.
The final native-colour contraction has bound
`676*max(abs(native generator))*(p-1) < 2^63`.
The gauge contractions have at most `676*(p-1)^2` per first jet, summed in
Python integers. All native coefficients retain their original normalization.

The derivative evaluations are valid exact linear functionals on any
polynomial cochain space. They may be appended to a common coordinate frame,
but their number alone does not prove independence or injectivity. At a
generic four-matrix assignment with a 52-dimensional gauge orbit, gauge
invariance alone permits at most `208-52=156` independent derivative
functionals. Four such assignments thus provide at most 624 directions,
which cannot saturate 704. The flavour identities can reduce that bound
further. Five or more points require an actual rank certificate; no full-rank
prediction is made.

All allowed native invariant recipes must remain available during a complete
basis search. In particular, literal networks of the full invariant metric,
bracket and Albert cubic may be required. This implementation accepts full26
trace products only and rejects other input types; it neither replaces an
Albert network by a colour-selection map nor asserts that Albert networks
are unnecessary. Complete 704-dimensional saturation, an invariant-bank
completeness argument and the other 904/9103/3720 spaces remain open.
