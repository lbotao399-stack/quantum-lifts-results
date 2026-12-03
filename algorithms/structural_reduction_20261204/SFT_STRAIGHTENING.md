# Complete finite-relation reduction in the registered third-page family

This proof is prospective mathematical work in the family sealed at
`fd23a5e71e7bbb9377b9fd26c75dac8619e2f196`. It is not a completed task receipt.
The original `p`, `N`, `S`, `Q0`, `Q1`, scalar-marker matrix `X`, auxiliary
`H,E,F`, and `first`/`second` adjoints retain their native meanings.

## 1. Whole-weight relation bounds

Set `N=p+5`, with `p>=6`. The three first-jet weights entering the lower
adjoint descent are

| Native grade | First-jet weight | Length | Ordinary SFT edges | Required ghosts | Maximum ghosts |
|---|---|---:|---:|---:|---:|
| 0 | `(p,p;0,0,0)` | `2p` | `p-6` | `2p` | `2p-6` |
| 1 | `(p-1,p-1;1,1,1)` | `2p+1` | `p-5` | `2p-2` | `2p-4` |
| 2 | `(p-2,p-2;2,2,2)` | `2p+2` | `p-4` | `2p-4` | `2p-2` |

Every reflection-even relation is a linear combination of determinant
diagrams from the orthogonal second fundamental theorem. Removing the
`N+1` determinant edges leaves open letter paths and closed components.
A single odd letter has three endpoint types. Repeating one such type
changes sign under exchange of the two identical odd coefficients and
therefore vanishes. At most three single paths per dotted component remain.
Every other path has at most twice as many odd letters as ordinary edges;
a closed component obeys the same bound. This proves every maximum in the
table. The first two rows are strictly deficient and have **no finite
relations in the entire stated weight**, without a flavour restriction.

## 2. Straightening inside a finite relation

Keep the complete stable adjoint identities

```
lambda Q1 = first Q0,
-first Q1 = second Q0.
```

Here `lambda` extracts the complete pure-target classical quotient. The
identities must be checked on every entering native column. They are not
inferred from a selected-support computation.

An adjacent graded interchange inside one open SFT path is the native Q0
image of its second Taylor jet. Replace that adjacent pair by this jet
inside the same determinant relation. Q0 of this finite relation is exactly
the original path-interchange difference: all other letters are first jets
and have zero Q0. The native divided-jet coefficients, including the
coefficient for two identical gauginos, are retained literally.

If either interchanged letter is a ghost, the second jet has at most one
scalar slot. Its Q1 image vanishes because the only other inputs are first
jets, so an active pair has at most two scalar slots; the native Q1 rule
requires three.

If both letters are scalars, the primitive is still an identically zero
finite SFT polynomial. The native finite-colour Q1 is an actual polynomial
differential operator and preserves polynomial identities. Its image is
therefore a finite relation in the **whole grade1 weight**. Section1 proves
that this specialization has no kernel. Consequently that Q1 image is
zero already as a stable trace polynomial.

In both cases the second adjoint of the path-interchange difference is
zero, by `second Q0=-first Q1`. Every functional of the stable commuting
quotient also annihilates the difference. Thus both the raw second pairing
and its commuting-functional correction are unchanged when **each SFT
open path** is graded-sorted. This does not sort different paths through
one another, and does not assume covariance of a canonical word homotopy.

The same argument kills every open path with a repeated odd letter.
Accordingly the nine non-identity quadratic-ghost auxiliary components,
and every pure-ghost path of length at least three, have zero value under
the corrected adjoint. Their omission is justified on the complete raw
relation ideal, not just after Cartan evaluation.

## 3. Exact list of remaining cores

After path sorting, at most one plus ghost and one minus ghost can occur
in a path. The only repeatable zero-defect nonsingle path is the mixed
two-ghost path with the auxiliary identity. This is the existing native
`pm` double path, with its original orientation.

At grade2 the available ghost-capacity difference is2. Omitting one of
the six single-ghost slots costs1. A mixed ghost/scalar path costs1.
A two-scalar path, a path with one scalar and both ghosts, or a closed
`S` factor costs2. These exhaust the possible surviving components;
any longer sorted path consumes more than the available difference.

The following table lists **all** balanced-dotted flavour-singlet
components. A scalar direction has the three original auxiliary choices.
The slots recorded in `plus` and `minus` are the original exterior marker
subsets. The native scalar determinant differential has order2.

| Native finite core label | Total repeatable `pm` paths | Other component | Components |
|---|---:|---|---:|
| `('pm','pm')` | `p-4` | One missing single slot of each dotted species | 9 |
| `('pm','ss')` | `p-5` | One two-scalar path | 9 |
| `('ps','ms')` | `p-6` | Two mixed scalar/ghost paths | 9 |
| `('pm','ps')` | `p-5` | One plus/scalar path and its missing plus slot | 9 |
| `('pm','ms')` | `p-5` | One minus/scalar path and its missing minus slot | 9 |
| `('pms',)` | `p-6` | One scalar/two-ghost path | 9 |
| `('pm',)` | `p-5` | No exceptional component; Pfaffian degree `N+2` | 1 |
| `('closed',)` | `p-6` | One closed native `S` factor | 1 |

The total is `6*9+1+1=56`. Every row except the indicated `N+2` row has
Pfaffian degree `N+1`. Including that extra row is harmless; the minimum
determinant generators already span the complete relation ideal.

These are precisely `orthogonal_glueball_second_sources.specs(6)` with
`p-6` additional identical mixed double paths. The implementation keeps the
old distinguished finite path markers. The added paths use the original
commuting double-path marker, whose exponent is extracted as a coefficient.
It does not replace separately marked paths by an unrecorded factorial.

For scalar completeness, the three single-scalar auxiliary directions are
the three columns of the original `X`. At most two additional scalar
directions occur in a nonsingle path. On the dense set where `X` is
invertible, each additional direction is a linear combination of its
columns. Every flavour-singlet polynomial of six scalar slots transforms
by the square of the determinant. Substituting those column combinations
therefore writes it as the determinant-square projector times a polynomial
in the extra direction coefficients. Multilinearity means the three basis
choices for each extra direction span every such coefficient. Polynomial
continuation removes the temporary invertibility condition. This proves
that the scalar-direction components in the table include the entire
flavour-singlet relation space after straightening.

Balanced dotted weights are retained without discarding their nonsinglet
components. If the whole dual chain is subsequently dotted-projected,
that projection maps the tested balanced relation space into itself.

## 4. Consequence for complete correction freedom

Compute all56 ordered-quotient rows and all56 second-adjoint pairings.
Solve for a functional of the **full** stable ordered quotient whose values
on every row equal those pairings. Equality on all rows, together with
Sections1–3, proves that the corrected second adjoint annihilates every
finite relation in the relevant invariant space. An explicit kernel basis
of the56-row presentation is useful audit data but is not the completeness
argument; the SFT and finite-ideal straightening are that argument.

The first adjoint descends because its whole-weight relation space is zero.
Both complete adjoint identities then annihilate every lower-page target
image and every homogeneous first/second correction. No particular
solution of the source continuation equation has been fixed in this proof.

The source and the whole dual chain are projected by the finite native
flavour/dotted singlet operator when their chosen homotopy is not literally
equivariant. Q0 and Q1 commute with that operator, and `S^p` is fixed.
All56 relation rows are already flavour singlets. Their computed pairing
with an unprojected dual therefore equals the pairing with its projected
dual. This supplies the full invariant-space descent without attributing
covariance to the original canonical homotopy.

## 5. Principal reference lower bound

The original complete native method and the later published tensor-natural
native/C++ method both use
`orthogonal_glueball_relation_span.relation_dimension(N,p,2)`. That exact
function iterates over every pair of partitions of `p-2`; each pair has
a nonzero exterior-character prefactor. There is at least one nonzero
scalar-character summand. Thus the fixed algorithm performs at least
the square of the number of partitions of `p-2` such iterations.

For `p>=11`, put `k=floor(sqrt(p-2))` in this counting argument only.
Any subset of the distinct parts `2,3,...,k+1`, filled to total `p-2` with
ones, gives a different partition, because

```
2+3+...+(k+1) = k(k+3)/2 <= k^2 <= p-2.
```

There are `2^k` subsets. The complete reference work is consequently at
least `4^floor(sqrt(p-2))` elementary iterations, before all its arithmetic,
source construction and certificate costs are included. This bound does
not charge the reference for its terminal replay loop; it may use its
previously known universal terminal theorem for free.

The new relation presentation has56 rows for every p. All nontrivial active
cores have bounded length; their extra `S` spectators and identical double
paths are evaluated by exact finite marker/binomial formulas. Their
coefficients have factorials of order at most a constant times p. The
implementation supplement must still give an explicit polynomial bit-work
bound for every stage and the independent verifier. A polynomial divided
by `4^floor(sqrt(p-2))` tends to zero.

The alternative historical Dot Gram route remains subject to the separate
reference eligibility audit: its archived replay imports part of the lower
page bank. This document does not treat an incomplete archived replay as a
valid complete reference or assert that it is slower.

## Verification status

The finite-ideal argument and all eight/56 combinatorial types were checked
independently by the higher-page lane. The implementation currently being
checked is `dressed_relations.py`; no p9/p10 result is supplied by this proof.
No gate is met until the complete registered tasks, exact resource/provenance
receipts, reference audit and independent decisive review all pass.
