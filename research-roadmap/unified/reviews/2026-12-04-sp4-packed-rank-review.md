# Independent pre-execution review of the packed Sp(4) rank method

Date: 2026-12-04, Asia/Shanghai.

**Decision: the mathematical method is valid for characteristic-zero rank
lower bounds.** No new rank search result is accepted by this pre-execution
review. The required positive minors remain to be computed and replayed.

Reviewed packed source SHA256:
`37a3229c1d99f91faf870a0713930646171e5b486a93b6164b403df4b679e594`.

## Literal operations

The review compared the seven-byte alphabet against the original tuple
ordering and parity, the trace rotations and transpose reversal against
`canonical_literal`, the odd-trace product signs, each exterior flavour
index replacement against `letter_action`, and every nonempty Taylor split
and preceding-letter sign against `q_word_literal`. They agree exactly.
The native charge excludes dotted jets, and all seven permitted
undifferentiated letters remain available. No colour or fermion component
is projected out of the full differential image.

The Pfaffian generator uses the original complete signed contraction list.
Its sources are literal rational rank-four symplectic identities. The
flavour action preserves that ideal. The packed highest projector is the
reduction of the original rational ordered projector, with no new
normalization. At this weight all root sums terminate after at most three
nonzero raising orders. The largest successive divisor is 30, so every
denominator is invertible at the chosen prime `1000003`. Early modular
vanishing of a raised row does not omit any nonzero reduced subsequent
term.

## Independent characteristic-zero highest-output check

The review added `verify_packed_projector.py`, which imports none of the
native or packed algebra. It realizes every possible polynomial GL(3)
irreducible type at degree fourteen containing weight `(8,3,3)` in explicit
symmetric powers of the defining and dual representations with a
determinant factor. The native flavour tensor space is a subquotient of
the fourteenth tensor power, so these models cover every possible
constituent, with arbitrary multiplicities.

The distinct polynomial actions `x_i d/dx_j - y_j d/dy_i` and exact
`Fraction` arithmetic verify both simple raising equations on every
projected monomial in all sixteen complete model weight spaces. Exactly
fifty monomials are checked. Every fourth root raising is also checked to
vanish. The full proof of this coverage is in `PACKED_RANK_PROOF.md`.

The verifier ran successfully and saved `packed-projector-proof.json`.
Its code SHA256 is
`71f904d401af8a8db53a350ced6e04957608a4b33f8243a3d4da88308e13bc20`.
Its recorded process CPU cost is `7374868` nanoseconds. This is a generic
representation-theoretic correctness control for the fixed native weight;
it computes no new identity-image rank or cohomology.

## The rank witness is sufficient without feature injectivity

Every complete image word contributes to one of 384 fixed signed integer
coefficient sums. These are explicit linear functionals on the complete
canonical native polynomial space. SHA256 is used only to define these
functionals deterministically. Hash collisions may reduce rank; no
randomness assumption or injectivity assertion is used.

A nonzero minor modulo `1000003` of these functionals on rationally defined
images implies the same-order rational minor is nonzero. Therefore the
underlying complete images are rationally independent. The argument does
not combine ranks from separate projections of one image. All its fermion
components occur in the same row before any functional is applied.

The rational projector output may differ from a stored primitive integer
control by a scalar. The controls explicitly determine and check a
nonzero scalar for each compared source; its image must match with exactly
the same scalar. Omitting primitive normalization cannot create an
independence witness from a rational dependency.

## Provenance correction requested and checked

The initial reviewed runner authenticated only its own source hash before
resuming. This review requested additional checks binding the control and
checkpoint to the original source pins, length, weight, prime, feature
domain and bucket count. The reviewed source listed above includes these
checks. Its control receipt must have the same current source hash, so a
receipt from before that hardening cannot authorize the new run.

The previously completed native control compares complete coefficients of
the first and last retained old recipe in every available block, including
all output words and squared differentials; it is not a selected-output
probe. The runner enforces rerunning controls for any changed packed
source. These controls validate code equivalence; the independent
characteristic-zero model calculation supplies the highest-output proof.

## Scope of a future completed result

Rank lower bounds 116 and 195 would, together with the complete character
dimension 311 and exact nilpotence, establish zero identity cohomology at
length twelve. The established universal length-eleven calculation then
implies zero finite Sp(4) incoming-source cohomology by the independently
reviewed quotient-complex argument. Partial ranks establish only their
printed lower bounds. No outgoing quantum closure, new fortuitous family,
all-order survival, or score increase follows from this review alone.
