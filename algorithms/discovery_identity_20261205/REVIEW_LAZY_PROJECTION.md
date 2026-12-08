# Independent review: complete quotients from trace-count projections

Reviewed before any new target computation. This document concerns the generic
algorithm in `filtered_quotient.py` and `FILTERED_PROOF.md`. It supplies no
new-rank dimension, candidate, relation, or existence claim.

## 1. Raw and highest identity completeness

The identity character is the difference between the stable and finite gauge
characters in the **complete** declared content. Every selected raw row is a
specified exact Pfaffian identity. A projected native-coordinate minor whose
size equals that character and whose determinant is nonzero modulo the
registered prime proves both independence and completeness over the rationals.
It also proves that projection is injective on the entire rational identity
space. The determinant being a unit at that prime proves completeness over
the localized integral coordinate lattice, so modular residues are liftable.

The three raising operators preserve trace count. Their full rational rank
is the raw identity dimension minus the highest identity dimension, both
obtained from complete characters. If a projected raising minor reaches this
rank, its exact kernel equals the full raising kernel: the full kernel is
contained in the projected one and the two have the same dimension. Exact
nullspaces of the selected original integer equations must still be checked
on all projected equations. A residue vector alone is never an exact vector.

Thus projected rational highest vectors, together with their raw recipe
combinations, represent a complete basis of genuine full highest identities.
Expanding every discarded coordinate is unnecessary for this conclusion.

## 2. The differential rank is exact after target saturation

Use the **same trace-count cutoff** for consecutive source and target identity
spaces. Literal `Q0` preserves the number of traces. Its image of a source
identity is a target identity. Since projection is injective on the entire
target identity space, the source-boundary rank equals the projected rank
over the rationals. A modular minor remains a lower bound until the exact
rank, or a dimension-saturating inequality, has also been established.

Universal Cartan replaces a trace by a single positive-colour power-sum
factor or by zero. Its literal coefficient is two for each surviving even
trace. It therefore preserves trace-factor count as well. The projected
joint map used by the code is a genuine coordinate restriction of the full
`(Q0, Cartan)` map.

The source-boundary rank and the target joint rank have sum at most the
complete target identity dimension. If their two modular lower bounds already
sum to that dimension, both ranks are exact and the fortuitous quotient is
zero. This justifies the implementation's zero-quotient shortcut.

## 3. The residual map gives the complete positive quotient

Compute the exact projected target joint kernel and quotient it by the exact
projected source-boundary space. Retain a complete rational basis of this
projected quotient. Each basis vector is a known linear combination of
genuine target highest identity recipes, so it has a unique full expansion.

Expand these quotient candidates only. Check equality between their literal
projection and the saved projected vector, and check every full raising
equation. Apply full literal `Q0` and full universal Cartan to the candidates.

The full residual is well-defined modulo source boundaries: `Q0` squares to
zero and universal Cartan vanishes on every universal `Q0` image. Every full
joint cycle projects into the projected kernel. Decomposing that projection
into source boundaries and the complete candidate basis lifts to the same
decomposition of full identities because target projection is injective.
The cycle condition is therefore exactly the vanishing of the candidate
combination's full residual. Conversely every combination with zero residual
is a full joint cycle. Hence the exact residual kernel is isomorphic to the
complete true quotient.

In dimensions, the code's exact equality is justified:

```
full target joint rank
  = exact projected target joint rank + exact candidate residual rank

fortuitous relation quotient dimension
  = complete target identity dimension
    - exact source-boundary rank
    - exact projected target joint rank
    - exact candidate residual rank.
```

This argument does not require the initially projected quotient to have
dimension one or to consist entirely of true cycles.

## 4. Exact nontriviality and independent verification

A rational functional supported on retained coordinates that annihilates
every projected source boundary also annihilates every full source boundary.
Pairing it against the full representatives gives the same result as pairing
against their projections. A matrix of exact identity pairings proves linear
independence of the true quotient classes.

An independent checker can avoid all full source highest expansions:

1. Reconstruct projected raw Pfaffian rows independently, and replay the
   complete characters and the native-coordinate unit minors.
2. Reconstruct the selected original raising equations and their nonzero
   minors. This identifies the complete rational highest kernel.
3. For an exact detector, evaluate its composition with projected `Q0` on
   every raw identity row. Show that this scalar row belongs to the rational
   row space of the selected raising equations. It then annihilates the
   entire highest kernel, including every source boundary required by the
   quotient argument.
4. Independently expand the actual candidate recipe combinations, and check
   full raising, `Q0`, Cartan, projection equality, residual kernels, and
   detector pairings.

The registered known-positive full replay implements the same primal-dual
logic in `REVIEW_positive_quotient.py`. Its receipt is
`REVIEW_POSITIVE_QUOTIENT.json`. It checks complete raw recipe expansions for
that existing control, but does not claim that this full-expansion cost is
the prospective truncated verifier's cost.

## 5. First-identity Cartan shortcut

The complete minimal-length Pfaffian theorem in
`REVIEW_PRIMITIVE_ROUTE.md` proves that at length `2N+2` the projection onto
`N+1` pair traces is injective on the full identity space, including arbitrary
native jets and graded alphabet specialization. Universal Cartan maps each
surviving pair trace to its distinct positive-colour power-sum generator with
literal coefficient two. Its `N+1`-factor component is therefore the same
injective projection multiplied by `2^(N+1)`. Lower-trace terms cannot cancel
that component. Consequently universal Cartan is injective on the complete
first identity space, and the joint rank there is its full identity character.

This can eliminate a source-identity construction in a generic quantum
completion block. It does **not** assert injectivity of the actual finite-rank
Cartan map, where the power sums satisfy finite-rank relations.

## 6. Claim boundary

The output remains a fortuitous **relation** quotient. A native finite cochain
requires a literal universal `Q0` primitive, verified independently. Primitive
family status additionally requires complete product, descendant, and known
family exclusion. The complete quantum and incoming-boundary checks remain
separate obligations. No score increment follows from this generic proof or
from reproducing the registered existing control.
