# Independent review of the complete finite-relation reduction

## Decision and scope

The finite-ideal straightening argument, the eight path types and their
56 auxiliary components are accepted as a complete **functional** reduction
for the registered `N=p+5`, `p>=6`, grade-two problem, subject to the two
complete native adjoint identities checked by each task. This does not
assert that the unstraightened finite-relation vector space has dimension
at most56. It asserts that a functional obeying those adjoint identities
can be tested on the56 components.

The complete F-B08 gate is **not approved by this review alone**. The final
task receipts, immutable implementation seal, full independent arithmetic
checks, reference eligibility and the uniform output issue stated below
remain separate requirements. In particular, three positive examples do
not prove a nonzero differential at every power.

Reviewed sources are authenticated in
`2026-12-04-structural-sft-check.json`. The independent checker is
`structural_sft_independent_check.py`; it reads no task answer. The check
passed: eight independently enumerated path types,56 components, all12
nontrivial second-jet identities, and the two factors2 required for
identical odd letters. The tests at powers6,7,8 are explicitly published
development controls, not new discoveries.

## 1. Why the lower finite kernels vanish

The orthogonal second fundamental theorem is used in the complete
reflection-even invariant algebra. Cutting a determinant generator gives
open paths and closed components. For each of the two odd first jets,
the three singleton endpoint types can each occur at most once. A
nonsingle open path uses one fewer ordinary edge than its length; a closed
component uses its length. Both contain at most twice as many odd letters
as ordinary edges.

The exact capacity differences are

```
grade0: 2p - [6+2(p-6)] = 6,
grade1: 2(p-1) - [6+2(p-5)] = 2,
grade2: [6+2(p-4)] - 2(p-2) = 2.
```

The first two weights therefore have no specialization kernel, before any
flavour or dotted-singlet restriction. This stronger statement is required
when a local scalar/scalar swap is used below. A singlet-only zero would
not suffice for that intermediate step.

At even defining dimension, the reflection-odd invariant sector cannot
map to the reflection-even target. That exclusion follows from the
reflection symmetry of the actual native maps; it is not an omission of
an admissible predecessor.

## 2. The sorting takes place inside the finite ideal

For each adjacent first-jet pair, the original second jet has classical
image equal to the graded interchange difference. The independent check
reconstructed all12 local identities from `Q_letter`. For identical odd
letters the interchange difference is twice the square, while the native
divided second jet has image equal to the square; the factor2 is retained.
No letter or coupling normalization is changed.

Replace that pair inside the same determinant diagram by its second jet.
The replacement still vanishes at finite colour because the determinant
tensor identity is independent of the substituted matrix entries. Its
classical derivative is the desired interchange difference: every other
first jet has zero classical derivative. Thus the sorting primitive is
itself in the finite ideal, rather than merely a stable primitive.

When the pair contains an odd jet, the merged second jet has at most one
scalar slot. A first-jet partner supplies at most one more slot, less than
the three required by the native one-loop operation. Its quantum image
vanishes. When the pair consists of two scalars, its quantum image is a
finite identity in the whole grade-one first-jet weight. The previous
capacity calculation proves this identity is already zero stably.

Using the complete identity `second Q0=-first Q1`, both cases give zero
second-adjoint value on the interchange difference. Every functional on
the stable commuting quotient also vanishes there. Repeated odd letters
are removed by the same argument, including the exact divided-jet factor.
This proves the raw functional reduction; a computation only after Cartan
restriction would not prove it.

## 3. Independent exhaustive inventory

After sorting, a path contains at most one odd jet of each species. The
independent enumeration starts from every possible scalar count from0
through6, both odd occupancies, and open/closed status. Keeping
`2*(ordinary edges)-(odd letters)<=2` leaves precisely the following
nonsingle components:

| Native component | Ordinary edges | Capacity cost |
|---|---:|---:|
| `pm` | 1 | 0 |
| `ps` | 1 | 1 |
| `ms` | 1 | 1 |
| `ss` | 1 | 2 |
| `pms` | 2 | 2 |
| closed `S` | 2 | 2 |

In the complete finite core there are four odd jets of each species and
at most three singleton slots of each species. Imposing those counts,
the scalar count, and at most two ordinary edges gives exactly

```
(pm,pm), (pm,ss), (ps,ms), (pm,ps), (pm,ms), (pms), (pm), (closed).
```

The first six patterns have nine components each: singleton endpoint
choices, scalar directions and, for `pms`, its three auxiliary directions.
The last two have one each. The exact count is `6*9+1+1=56`. The lone
`pm` pattern has Pfaffian degree `N+2`; all remaining components have
degree `N+1`. Adding `p-6` repeatable mixed paths gives the registered
family. No additional long sorted path or repeated odd path meets the
capacity bound.

The scalar-direction argument can be made without assuming an unproved
restriction of the scalar tensors. Put the three ordinary auxiliary
directions in the columns of the original `X`. On the open set where
`det(X)` is nonzero, express each extra direction in those columns. An
invariant of scalar degree six has the determinant-square character.
After factoring `det(X)^2`, it is multilinear in the at most two extra
direction coefficients. Its values on all three basis columns for each
extra direction determine every coefficient. These are precisely the
enumerated auxiliary choices. The determinant-square differentiation has
nonzero normalization, and polynomial continuation removes the temporary
invertibility condition. This is why the finite list tests the entire
flavour-singlet relation space after sorting.

## 4. Correction to the frozen projector wording

The last paragraph of `SFT_STRAIGHTENING.md`, Section4, says that the rows
are flavour singlets and therefore pairing with the projected dual is
unchanged. This is correct for the **flavour** projector. It must not be
read as asserting individual-pairing equality for the combined
flavour-and-dotted projector: the rows have balanced dotted weight and
need not be dotted singlets.

The valid sufficient argument is stronger at the level needed here.
The corrected dual annihilates the entire flavour-singlet,
balanced-dotted finite-relation space. The dotted Casimir projector
preserves that space, the finite ideal and the native maps. Its transpose
therefore also annihilates that entire space. The identities survive
projection, while the pure target is fixed. Individual raw second
pairings need not be separately invariant under dotted projection.

This correction changes neither a frozen source byte nor an execution
coefficient. It supplies the precise missing qualification in the prose.

## 5. All homogeneous corrections are retained

Write the two existing adjoint identities in their native names:

```
lambda Q1 = first Q0,
-first Q1 = corrected_second Q0.
```

The commuting functional subtraction does not change the second identity.
The first adjoint descends because the grade-one kernel vanishes. The
corrected second adjoint descends by the complete finite-ideal argument
and the56 exact row equalities.

For any finite closed leading cochain and any allowed continuation,

```
lambda Q1 x0 = first Q0 x0 = 0,
lambda Q1 x1 = first Q0 x1
              = -first Q1 x0
              = corrected_second Q0 x0 = 0.
```

For two admissible first corrections whose difference is closed, and
corresponding second corrections, the same two identities make the
change of the final target pairing zero. Every finite predecessor lifts
to a trace representative by the first fundamental theorem. Consequently
the argument includes all finite-colour homogeneous freedom, not only the
kernel of the56-row presentation or one chosen chain solution.

The code's `tree_columns` enumerates all columns entering the supported
classical functional by adjacent pair merging; the inverse one-loop
generator enumerates all columns entering the lower functional. Their
union is the correct finite list on which to verify the complete adjoint
identity. Columns outside that union pair to zero on both sides.

## 6. Uniform output remains an acceptance question

The unchanged gate asks for a correctness/completeness proof and an
asymptotic reduction on the same unbounded family. The frozen registration
additionally requests a nonzero third-differential certificate in its
output. The algorithm's polynomial cost bound also applies when it
terminates with a failed candidate, but such an exit does not supply the
requested positive certificate or a complete no-lift result.

Therefore the accepted finite-relation reduction and three possible
successful tasks must not silently be promoted to an all-p nonvanishing
theorem. A full-gate assessment must either prove the registered uniform
positive construction, including existence of its continuation and
nonvanishing, or identify an explicit unchanged pre-registration output
contract that already allowed a complete zero evaluation. Replacing the
registered task afterwards by an attempt, a partial candidate test or a
certificate verifier would not resolve this issue.

The present review introduces no new normalization, no omitted derivatives,
no fortuitous-family claim and no untwisted physical energy claim.
