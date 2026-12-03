# SO(11): a generative source, complete lower-page descent and exact contractions

The prospective task is `SO11-j36-S6-d3` in
`so11-task-proposal.json`. Its source is the normalized polarized Pfaffian
formula followed by the explicitly registered natural reversal homotopy.
The implementation computes its third coefficient. The historical number
8640 and historical expanded source, corrections, dual rows, ranks and
selected finite-relation indices are prohibited solver inputs.

The mathematical claim concerns the pinned relative holomorphic jet complex
and its exact rational one-loop kernel. Its comparison with physical local
operators remains the comparison assumed by the original source. This
calculation does not establish a physical energy or instanton statement.

## 1. A natural right inverse on first-jet odd-trace polynomials

The native first jets are the three scalar letters and the two dotted ghost
letters. Their tree differential is zero. The native second-jet differential
is their graded commutator, with the original divided-jet coefficients. In
particular, two equal odd first jets produce the coefficient two when a
commutator is lifted; no additional normalization of the second jet is made.

Fix an ordered trace of odd length. Reverse its order by the explicit
bubble sequence used in `orthogonal_odd_trace_primitive.py`. At every swap,
insert the second jet whose tree differential is the difference between the
two adjacent orders. Multiplying by the accumulated Koszul signs and by the
original factor one half makes the differential telescope to

```
(ordered trace - graded reversal of that trace) / 2.
```

Orthogonal transposition identifies the graded reversal of an odd-length
trace with minus the original trace. Thus the differential of this primitive
is exactly the original trace.

The new `natural_primitive` sums this operation over **all** `2*length`
cyclic and reversed presentations, retaining repeated presentations with
their multiplicity and multiplying by their native orientation signs.
Division by `2*length` makes it descend to the cyclic/reversal quotient.
A signed stabilizer with negative sign annihilates the average, as required
for a zero trace coordinate. The construction does not select a preferred
letter, a canonical cut or a flavour-dependent presentation.

For a multitrace, apply this trace operation at every odd-length trace factor
with the graded prefix sign. Sum the results and divide by the number of
odd-length factors. Each summand differentiates to the same complete
multitrace. Consequently

```
Q0 natural_primitive(word) = word
```

on the entire ideal of **first-jet** multitraces containing an odd-length
trace. Graded factor permutations permute these summands with exactly the
native signs; repeated odd factors and their zero coordinates are respected.
This statement is a right-inverse identity on this specified domain. It is
not a claim that the operator contracts the entire jet complex.

Every merge is the native bilinear map from two first jets to their second
jet. Its coefficients are those of the exterior scalar slots and divided
dotted powers. The presentation weights and the number of chosen factors
depend only on trace lengths and parities. The operator therefore commutes
with the scalar and dotted linear actions. It is a tensor-natural definition
on trace equivalence classes, rather than a projection onto physical states.

`natural_leading_terms` is its exact transpose. It enumerates every possible
reversal merge and includes the full graded signs. In the transpose, repeated
dihedral presentations can be combined: their common multiplicity cancels
against `2*length`, leaving division by the size of the distinct dihedral
orbit. A negative signed stabilizer is still zero after canonicalization.

The generic executable check `so11_validate_algebra.py` covers every
canonical first-jet word with trace lengths 3, 5 and 2+3. It verifies each
tree identity, every forward support coefficient against the transpose,
and all three simple raising commutators. These finite checks accompany the
tensor argument; they do not replace its all-degree statement.

## 2. Complete symmetry restriction of the first action

The source Pfaffian coefficient has scalar determinant degree three and
contains the full top exterior product of the six single ghost markers.
It is invariant under the scalar and dotted special linear groups. The
natural homotopy and the native supercharge commute with those groups, so
the entire first action has the same invariance.

The commuting quotient at native weight `(4,4,2,2,2)` consists of products
of even-length sorted first-jet traces. Each ghost occurs at most once in
one trace; repeated odd trace generators are omitted. `terminal_commutators`
enumerates all such products. The tree sorting homotopy proves that they
span. The exact trace-to-distinct-Cartan-plane matrix is triangular by the
number of trace factors; its nonzero diagonal factors are the original
powers of two, orientation signs and multiplicity factorials. It proves
their stable independence.

`invariant_frame` constructs the full scalar simple-root and dotted raising
matrices on this complete quotient. Rational row reduction constructs their
entire joint kernel. Its free-coordinate rows form an identity matrix, so
restriction to those coordinates is injective on the entire invariant
subspace. The code supplies every kernel coefficient, every raising matrix,
the restriction indices and the reconstruction of all original coordinates.
No dimension or pivot is read from a result table.

Only the complete parent set incident on these restriction coordinates is
needed to evaluate the first action. Exact equivariance then reconstructs
every original commuting coordinate. This reduction applies to the entire
invariant quotient, rather than the span of a chosen source or a few images.

The algorithm also accumulates the third pairing in the same parent pass.
The natural source is covariant under all flavour permutations and exchange
of the dotted components. The character is the cube of the determinant in
each group. Native antisymmetric flavour-slot signs and trace signs therefore
relate all coefficients within each of the twelve-element permutation
orbits. The code sums **all** original parent contributions into the orbit
representative. A negative stabilizer gives an exact zero, and no parent is
discarded on the basis of a numerical probe.

## 3. Direct cyclic transfer for each Pfaffian trace polynomial

The original coefficient engine expands one half of the trace logarithm.
A tiling with `m` auxiliary paths contributes

```
(-1)^(m+1) / (2*m)
```

before its marker and auxiliary-matrix coefficient. The old implementation
repeats this expansion at every cyclic and reversed presentation.

On the cyclic word, each tiling is encountered at precisely its `m` path
boundaries. These `m` copies cancel the denominator `m`. Transposition of
the skew auxiliary-colour matrix gives the equal reversed contribution,
canceling the remaining factor two. A canonical word with a nontrivial
dihedral stabilizer retains the factor

```
number of distinct dihedral presentations / (2 * word length).
```

`CyclicRelation.trace` marks the unique path containing position zero.
Its start is at one of at most the maximum path-length preceding positions;
the marked path must extend strictly past position zero. It is then followed
by the ordinary ordered auxiliary-matrix transfer around the remaining
cycle. This enumerates every cyclic tiling once. The first path has sign
plus and every subsequent path contributes minus, giving exactly
`(-1)^(m+1)`. Marker compatibility and every exterior sign are unchanged.

This removes redundant presentations and intermediate rational divisions.
It changes neither the Pfaffian formula nor any polynomial coefficient.
It works with the same single, double and triple path catalogues used by
the complete correction and finite-relation calculations.

## 4. Complete lower pages and unrestricted homogeneous corrections

The solver constructs both adjoint rows using the original exact tree
homotopy and the native one-loop kernel. For each adjoint equation it
enumerates the union of all inverse tree columns and all inverse quantum
columns capable of pairing with either side. Every other native column has
zero incidence on both sides. The full finite union is checked exactly.

The pure ghost target has a one-dimensional stable tree quotient. The
orthogonal invariant-tensor character gives zero finite relations at the
target and at the first adjoint weight. At the second adjoint weight the
solver generates Pfaffian relations from deterministic path recipes until
their exact native coefficient minor saturates the character upper bound.
It reconstructs every entry, rather than importing selected rows. The
commuting functional subtracted from the second adjoint is solved from the
generated relation data. Its corrected value is checked to vanish on the
entire character-complete finite-relation space.

The target is a scalar-flavour singlet. Equivariance permits its complete
earlier-image test in the full flavour-singlet component; non-singlet
components cannot map to it. The lower relation calculation retains the
entire balanced dotted weight, which contains every dotted singlet that can
contribute. No choice of homogeneous first or second correction is fixed to
obtain an obstruction: the complete descended adjoint identities annihilate
all of their contributions.

## 5. Executable source and all corrections

The degree-15 normalized source Pfaffian is a relation in eleven colours.
Its natural primitive is the new `O0`. The solver constructs every correction
Pfaffian prescribed by the generic recipe catalogue and solves its full
commuting-coordinate system for the first finite correction. It retains
the entire reconstructed residual on the original quotient.

The native formulas are

```
O1 = h_tree(sum_j correction_coefficients[j] * relation[j] - Q1 O0)
O2 = -h_tree(Q1 O1)
O3 = -h_tree(Q1 O2).
```

The first argument has zero complete commuting section. Every term of the
second argument has odd total first-jet length 13, so its section is zero
term by term. The last argument is a pure-ghost polynomial; its only possible
section is the dynamically computed coefficient of `S^6`. The complete
terminal homotopy is regenerated on every canonical pure-ghost word.

`so11_oracle.NativeChain.coefficient` makes every formula executable. A
quantum coefficient enumerates every inverse native one-loop parent. A tree
homotopy coefficient enumerates the finite set of all orientations of the
unmerged first-jet multiset and checks the direct forward incidence. The
recursion decreases the correction stage and terminates. Thus the lazy
certificate specifies all native coefficients, including ones that the
compressed contraction does not need to materialize.

Every cochain at the registered correction charges and length has total
first-jet excess one. This applies to arbitrary homogeneous corrections as
well as the exhibited representatives. On `r+1` inputs there are at most
`r+2` flavour slots, whereas a bare order-`r` fan requires `3*r`. For every
`r >= 2`, `r+2 < 3*r`, so all bare higher-order maps vanish on those complete
spaces. The final cochain has no flavour slots, and its first quantum map
also vanishes. The descended adjoint pairing therefore gives the complete
polynomial identity

```
Q(O0 + hbar O1 + hbar^2 O2 + hbar^3 O3)
    = hbar^3 * third_coordinate * S^6.
```

The reported coefficient must be nonzero and independently verified before
the task is accepted. Neither a successful partial stage nor this method
document by itself earns a research point.
