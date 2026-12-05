# Exact finite identities without a finite source frame

The implementation uses the existing native divided-Taylor letters, defining
matrix trace, graded cyclic signs, graded Sp reversal and three bosonic raising
operators. It changes no matrix, trace, differential or state normalization.
`identity_source.py` constructs identity spaces; an unsaturated calculation is
unknown and never a positive cohomology certificate.

## Pfaffian provenance

For each native homogeneous adjoint matrix, its product on the left by the
existing symplectic form is a symmetric two-index tensor. Attach two fundamental
ports to each such tensor. The complete antisymmetrization of `2*N+2`
fundamental indices vanishes in fundamental dimension `2*N`. Pair the remaining
ports arbitrarily using the inverse symplectic form. Expanding the
antisymmetrization as its Pfaffian gives a finite integer sum of complete
contractions that is exactly zero.

If both ports of one symmetric tensor are selected, their interchange kills
the antisymmetrization. Useful generators therefore select one port from each
of `2*N+2` distinct matrix slots. The two ports are symmetric, so the code
selects the first port in each such slot. This is a generator choice and is not
a completeness assumption.

Every complete pairing is a disjoint union of cycles after the two ports of
each adjoint tensor are joined. A traversal reverses an inverse-form edge with
a minus sign. Reordering odd matrix slots from the original slot order into
cycle order contributes its full Koszul sign. Their product, the literal
Pfaffian sign and the unchanged native trace canonicalizer determine each
integer trace coefficient. `pfaffian.py` implements these steps explicitly.

The existing generic cycle-diagram implementation in
`sp4_discovery_20261204/minimal_relation_witness.py` is also used for the
efficient minimal-degree generator. Its convention sets the leading product
of `N+1` two-letter traces to coefficient one. The independent port expansion
differs by the whole-polynomial sign `(-1)^(N+1)` for the fixed complementary
matching. This is an identity sign convention, not a change of native trace.

The graded commutator of two homogeneous adjoint matrices is again adjoint.
Replacing exactly one homogeneous Pfaffian slot by
`left*right - (-1)^(parity(left)*parity(right))*right*left` consequently gives
another exact identity. Placeholder parity is checked by construction.

The uniform control packet contains 35 exact integer/exterior evaluations,
10 complete coefficient comparisons against the independent generic diagrams,
the native degree-eight Sp3 trace identity, a nonzero larger-rank control, and
arbitrary complementary pairings. It contains no new rank-five target answer.

## Complete raw identity spaces

For each exact letter content, the native invariant-character routine gives
the stable trace-space dimension and the finite-rank dimension. The stable
rank used is at least the number of adjoint slots. Their difference is the
complete rational identity dimension. Different exact contents are direct
summands because every native letter can be rescaled independently.

Every generated row is an integer identity by the provenance above. Select
independent rows modulo the recorded prime until their number equals this
exact character difference. The nonzero native-coordinate minor makes the
selected rows rationally independent, so they span the full rational identity
space. In addition, the minor is a unit over the localization of the integers
at that prime. If an integral vector lies in their rational span, its
coordinates in that basis are integral at the prime: solve its selected
native coordinates using the unit minor. The selected basis therefore spans
the complete localized identity lattice. This latter statement is needed for
highest-weight reduction modulo the prime.

The generator has a finite deterministic recipe budget. Failure to reach the
character dimension records an incomplete packet and raises `Unresolved`.
No assertion that a specialized generator stream spans all identities is
used in place of this saturation check.

## Complete highest-weight restriction

Native raising preserves the jet-order/theta-count skeleton. Retain every
skeleton and every native fermion degree. On each skeleton, apply all three
literal raising operators jointly to its complete raw identity basis.
The Weyl character differences give the exact highest-weight identity
dimension. Thus the exact rational raising rank is raw identity dimension
minus that highest dimension.

Accept the modular raising matrix only when a nonzero minor reaches this
known exact rank. This makes the localized raising map have a unit maximal
minor and no larger rational rank. Its kernel consequently reduces onto the
complete modular kernel. Every computed modular kernel vector is the
reduction of an actual localized rational highest-weight identity.

The packet explicitly labels modular coefficients as residues. It does not
present their integer representatives as exact highest-weight polynomials.
When `--exact` is requested, it computes a rational nullspace of selected
original integer raising equations, divides only the common integer factor
of each coefficient vector, and checks every equation of the full literal
raising map. The complete character dimension checks completeness again.

## The coupled differential and the zero-only conclusion

Apply the existing literal `Q0` to the joint direct sum of all highest-weight
identity residues. The derivative is never split into separately solved
fermion-degree complexes. Since these residues lift to actual identities,
every nonzero modular image minor is a valid lower bound on the rational
rank of `Q0` on the complete source identity space.

The outgoing identity dimension is obtained independently from the complete
stable and finite highest-weight characters. If the image lower bound reaches
this dimension, the source-identity image is the entire outgoing identity
space. Therefore every stable boundary that becomes a finite identity is
already the differential of a source identity, and the fortuitous quotient
is zero.

If saturation fails, the difference between outgoing identity dimension and
the certified image lower bound is only an upper bound on the fortuitous
dimension. The result remains unresolved. A positive discovery requires a
complete primitive constructor, a full cohomology quotient and exact
coefficient checks; none follows from a nonzero upper bound.

## Optional leading-coordinate acceleration

At lengths `2*N+2` and `2*N+3`, `--leading` retains only trace monomials with
`N+1` traces until after the highest-weight equations are solved. The leading
projection of a minimal Pfaffian is its one pair-trace word. The leading
projection of its commutator substitution is obtained by applying that same
literal substitution to the pair-trace word. Projection preserves exact
coefficients; these projected rows are **not** called finite identities.

Each projection belongs to a specified full identity recipe. A unit minor
among projected coordinates is a unit minor of those full identity rows.
If their number reaches the full character codimension, the full recipe rows
therefore still form the complete localized identity basis.

Raising preserves trace count, so raising the projections gives exactly a
coordinate projection of the full raising matrix. Its rational rank is at
most the complete rational raising rank fixed by the character calculation.
If a modular minor of the projected matrix reaches this full rank, both
rational kernels coincide and the same localized-kernel lifting argument
applies. This argument does not assume that projection is injective on any
shifted target weight.

Only recipes entering a highest-weight combination are then expanded into
their full native trace polynomials. The code checks the full modular raising
equations for every expanded residue; with `--exact`, it also checks all full
integer raising equations. `Q0` is applied only after this complete expansion.
Failure of either rank saturation remains unknown, just as in full mode.

`--decorated` extends this option to length `2*N+4`, retaining trace counts
at least `N+1`. It adds three exact constructions: multiplying a Pfaffian by
a two-letter trace; replacing a slot by a cubic word plus its graded reverse;
and replacing two distinct slots by their graded commutators. The adjoint
anti-involution sends a cubic word to minus its graded reverse, so that cubic
sum is adjoint with the exact parity of its three inputs. All coefficients,
including coincident-letter factors, are retained. No division by two or
symmetrization factorial is introduced.

For a trace-product generator, both the leading Pfaffian trace count and its
next trace count can contribute to the retained projection. The code expands
all generic diagrams meeting that cutoff before multiplying. For the two
adjoint substitutions, only the original leading pair-trace term contributes
to that projection. Thirty exact integer/exterior controls compare each
projected generator to the literal projection of its full expansion, for
both ranks three and four and five parity patterns per construction. The
complete character saturation remains mandatory and no spanning theorem for
these three construction types is assumed.

## Positive quotient through universal Cartan

Under the independently reviewed stable Cartan injection, a formal cycle is
a formal boundary exactly when its universal symbolic Cartan restriction
vanishes. Thus on the complete outgoing identity space, take the joint
kernel of the full literal `Q0` and exact universal Cartan maps. Divide that
kernel by the full literal image of the complete source identity space.
`identity_quotient.py` implements this complete quotient and tags the two
coordinate spaces separately.

First, unit modular minors give lower bounds for the source-image rank and
outgoing joint-map rank. Subtracting both from the complete outgoing identity
dimension gives a rigorous quotient upper bound. Zero is a complete negative
answer. A positive upper bound is still unknown.

For a positive answer, lift complete source and target highest identity bases
over the rationals. Select independent integer equations using modular
minors, compute their exact nullspaces and check every full original equation
on every nullspace vector. This proves the exact joint kernel dimension and
the exact source-image rank. Independent representatives are retained only
when their modular rank reaches the now-known exact quotient dimension.
Finally construct exact rational native-coordinate functionals, check that
they annihilate every complete source identity boundary, and check that they
pair as the identity matrix with the chosen representatives.

The resulting objects are exact fortuitous *relation* classes. A full
explicit native finite cochain representative still requires constructing a
literal formal primitive. The quotient receipt clearly records whether
that additional step has occurred; the identity solver does not conflate a
relation polynomial with its primitive.

## Reproducibility scope

The packet records every selected raw identity's exact generating recipe,
every content character count, its native-coordinate unit minor, every
highest-weight rank minor, every modular kernel combination, and the joint
`Q0` image minor. Raw polynomial rows are stored as exact integer coefficient
tables, including all native trace terms. The source producer and independent
port generator hashes are recorded in the receipt. A caller must freeze and
prospectively register the task window before computing new task answers.
