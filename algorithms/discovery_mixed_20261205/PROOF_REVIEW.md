# Independent review of complete mixed-flavour discovery

## Mathematical decision

The relative-image theorem in the preceding discovery package remains valid
for all complete mixed-flavour cochains. Its hypotheses concern exact chain
specialization and complete identity subspaces; they do not require a single
fermion degree or stable acyclicity. The existing native differential can send
a source of fermion degree `d` to degrees `d-1` and `d+1`. Therefore the full
kernel, image and fortuitous quotient must be computed jointly.

The implemented skeleton decomposition is used only to construct independent
evaluation coordinates. Each skeleton fixes the number of odd letters. Its
own exterior degree is supplied to the native evaluator. Every skeleton and
every degree is retained, and every differential row is evaluated in their
concatenated direct sum. Source identities, identity images, candidate kernels
and separating functionals are subsequently treated jointly.

`REVIEW_CONTROLS.json` contains an exact generic counterexample to separating
the quotient calculation by source degree. The source degrees are `1,3`,
target degrees `2,4`, the differential rows are `(1,0),(1,1)`, the outgoing
identity is the second target coordinate, and there are no source identities.
The joint fortuitous dimension is `2-1-0=1`. The mixed source combination
`(-1,1)` has finite derivative zero and formal derivative `(0,1)`. Treating
the two source degrees independently instead returns `0+0`, losing the class.
This is an algorithm control, not a claimed physical cohomology class.

## Modular zero certificate

The new negative-only shortcut in `MODULAR_ZERO_PROOF.md` is valid under the
complete native packet obligations explicitly retained by the implementation.
A full source integer evaluation matrix has rank equal to the exact finite
character dimension, certified by its nonzero modular minor. Its rational
kernel is therefore the entire finite-rank identity kernel. The chosen minor
is a unit over the integers localized at the prime. Solving against it gives
a basis of that kernel whose reduction is the full modular kernel.

Applying the literal integral differential to those kernel vectors gives a
modular rank lower bound for the rational identity-image rank. Independently
evaluating the complete stable differential image gives a lower bound for the
finite-image rank. Subtracting both lower bounds from the completed exact
rational stable-image rank bounds fortuity from above. Zero bounds prove zero.
Positive bounds remain unresolved and enter the complete rational fallback.

The independent checker uses one global source-frame kernel solve, whereas
the producer solves its separate skeleton minors. It reconstructs all native
frame entries and selected integer minors, then checks the complete projected
identity image. A zero upper bound also saturates both lower ranks: neither
actual rational rank can increase without making the nonnegative fortuitous
dimension negative.

### Source-only saturation corollary

Every derivative of a complete finite source identity is an outgoing finite
identity. If a modular lower bound on the identity-image rank reaches the
entire outgoing identity dimension from the exact characters, those two
spaces are equal. The relative-image quotient is then zero. This remains
true without constructing the outgoing basis or its finite evaluation frame,
and without a completed rank of the entire stable differential.

Only a complete source basis, its character-saturated integer frame, the
literal source differential, the full modular source identity kernel and
the exact outgoing identity character dimension are required for that
particular saturation certificate. Projection onto any valid stable literal
word coordinates can only decrease the image rank. Thus a projected modular
rank equal to the complete outgoing identity dimension already suffices.
The stable trace-coordinate theorem remains a required mathematical input.

This is a proved optimization opportunity. The registered constructor in
this package still constructs the outgoing basis/frame and complete stable
rank; its timing is not presented as a measurement of the source-only route.

`MODULAR_ZERO_REVIEW.json` compares the helper with independently implemented
Fraction Gaussian elimination and rational source kernels on 180 compatible
small exact chain-specialization problems. Of these, 137 give proved zeros
and 43 remain unresolved. An additional exact-zero problem has modular upper
bound one and correctly remains unresolved. A genuinely nonzero quotient also
remains unresolved. Empty dimensions and malformed inputs are checked.

## Characteristic-zero fallback and bounds

The complete rational branch reconstructs all source identities and every
candidate using rational coefficients, then checks bounded integer zeros at
enough distinct primes. After denominators are cleared, any projection to
one skeleton has coefficient one-norm no larger than the original complete
row. Its exterior factorial is at most the factorial of the maximum retained
degree. Consequently the existing bound with that maximum degree bounds every
evaluated coordinate. The checker recomputes the denominators, integer bound,
distinct prime list and every zero residue in each actual degree.

No modular zero becomes a characteristic-zero rank upper proof. The complete
stable differential rank is independently recomputed over the rationals with
FLINT on separately reconstructed support components. For rational positive
certificates, literal derivatives, all source identities, exact identity-image
ranks, candidate closure and all detector pairings are checked.

## Independence and provenance

The new producer and its mixed frame evaluator are not imported by
`independent_review.py`. The reviewer uses the prior literal Taylor splitter,
signed trace canonicalizer and raising equations; literal Young rim-strip
characters; independent skeleton assembly; and full FLINT rational ranks.
The historical native finite-matrix evaluator is shared. Its distinct NumPy
word evaluator supplies direct controls, and every recorded frame coordinate
is reconstructed. This is a stated shared kernel, not a claim of two wholly
independent finite-matrix arithmetic implementations.

The first two constructor packets use the prospectively frozen initial
producer snapshot. Its bytes are retained in `source_snapshots`; the later
generic dtype guard does not alter those execution records. The first review
invocation encountered a metadata schema mismatch in the archive manifest
before mathematical replay. That failed log is preserved; the checker then
added exact authentication for the new snapshot schema. Both corrected full
replays pass without changing constructor outputs.

The completed mathematical scope and review receipts are tracked in
`PANEL.json`. Character-only exclusions and differential-based decisions are
distinguished. This review establishes classical fortuity decisions only;
it supplies no primitive-product, novelty, quantum-lift or score claim.
