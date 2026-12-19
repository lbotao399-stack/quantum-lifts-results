# Actual old-functional native word evaluation

**Canonical score 76/100; no gate change.** This supplies the missing
on-demand evaluation interface for the old five-dimensional dual kernel,
with an executed nonzero test using the original pinned coefficients.
It is not a completed third-order coupled solve. The all-input
restoration and descendant/matter integration test are separate tasks.

## Exact transport without constructing a selected cochain

Use the native metric and the same relative highest-line pairing as
[the old 239-coordinate construction](../f4_seventh_extension_20261212/TENSORS.md).
Every input is a literal ordered exterior word. The two scalar triples
and the two ghost words retain their order. No new cochain is mapped to
a chosen irreducible subspace. Instead the original expression for a
*known covector* is evaluated by recursively transporting native actions
between its arguments, then summing every summand in its fixed coordinate
expansion. All 239 original rows and five columns are read, including
the two homogeneous freedoms. A summand whose original five-column
coefficient block is identically zero contributes zero.

For a covector pairing of two arguments with Casimir eigenvalue
\(c(\lambda)\) on its first tensor leg, let \(x\) have weight \(\beta\).
The ordered quadratic Casimir identity on the full native argument is
\[
C x=c(-\beta)x+\sum_{E>0,F=-E}2B^{EF}EFx.
\]
Here \(c(\nu)=(\nu,\nu+2\rho)\), with the original metric, and \(F=-E\)
means the opposite root, not a choice of root-vector sign. This follows
by writing \(FE=EF-[E,F]\) in the invariant quadratic Casimir. The
sum of the bracket terms is the Cartan action of \(2\rho\).

For an invariant bilinear covector \(h_\lambda\), the identity
\(h_\lambda(Ex,y)=-h_\lambda(x,Ey)\) gives the exact scalar evaluation
recurrence
\[
(c(\lambda)-c(-\beta))h_\lambda(x,y)
=-\sum_{E>0,F=-E}2B^{EF}h_\lambda(Fx,Ey).
\]
The identical recurrence holds for a known highest tensor contracted
on its first exterior leg: its contraction map intertwines all positive
roots, and the native invariant metric on the second leg transfers
the action with the minus sign. The Casimir label in that recurrence
is the original first-leg highest weight.

In every recursive term the first weight strictly decreases. If
\(\beta\) occurs in the known representation, its norm is bounded by
the highest weight norm and its pairing with \(\rho\) is at least the
lowest weight pairing. Thus \(c(-\beta)\le c(\lambda)\), with equality
only at \(\beta=-\lambda\). At the lowest line one evaluates the
original lowest tensor against the literal argument using its pairing
with the opposite highest vector divided by their nonzero metric
pairing. For other nonpositive denominators the scalar contribution
is zero by the weight bound. This is a terminating computation of a
number, not a projection of the input cochain.

At the outer lowest total scalar weight \(-\lambda\), the invariant
pairing in the old convention has exactly the coefficient given by
the scalar highest tensor and the ghost highest tensor with the
original involution \(\theta\) applied. Its highest-line normalization
is one in the original relative pairing, as in TENSORS.md. Evaluate
each of these two highest tensors by the same recurrence on the
first exterior factor. The first scalar factor uses every one of the
five original exterior-cube branches; the first ghost factor uses both
original harmonic exterior-fifth branches. The ghost seeds stored as
\(e_a\wedge u^-_4\) are converted to sorted five-letter words with the
literal insertion sign. The final contraction uses the native metric,
not a coordinate Euclidean dot product.

The result in [matter_old_evaluator.cpp](matter_old_evaluator.cpp)
is a rational value for each of the five original columns. The
query mode reads four decimal bitmasks for the two three-letter
scalar words and two five-letter ghost words. The matter mode reads
the matter and complementary scalar colours, then the two scalar
masks and the two four-letter ghost masks. It sums all seven active
positions of [the literal fan assembly](MATTER_RHS_ASSEMBLY.md)
on the actual old values, returning the fixed integral fan numerator
\(2F\) in the prior convention. The overall original \(Q_1\) pair
coefficient still has to accompany this numerator when it is compared
against the original \(Q_0\) equation. No physical inner product or
new normalization has been inferred.

## Executed independent exact controls

The local [word-transport control](old_word_transport_control.js)
rebuilds the original native metric and all Lie brackets. It compares
the recurrence on the full 52-by-52 adjoint metric and on the full
bilinear native exterior-square bracket pairing
\(B([x_1,x_2],[y_1,y_2])\). The latter is tested on **all 1326 by 1326**
literal pairs, including every off-weight zero. It is not a dimension
or rank improvement.

* Native metric inverse coefficients: 2704.
* Adjoint coefficients: 2704, with 58 nonzero.
* Exterior-square logical pairs: 1758276.
* Weight-compatible exterior-square pairs: 10500, with 6304 nonzero.
* Exterior-square lowest-line boundary values: 121.

All comparisons pass. The [control receipt](old-word-transport-control.json)
was independently reproduced by the new GitHub Actions job. The
separate GMP/C++ dense native adjoint implementation also reproduces
all 2704 entries.

The [actual old-top replay](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49237547552)
completed successfully. It authenticates the original 239-by-5 kernel,
finds its maximal nonzero support label \(0040\), offset 77, with one
scalar and five ghost copies, and reconstructs the original five
integral ghost columns with their pinned SHA-256. The native exact
highest, mixed and spin equations are checked. The scalar input is
reconstructed in the old coordinate order by the original literal
one-box transfer equations; the single historical extremal-coefficient
helper is replaced by its explicit metric sum, and every transfer row
is evaluated on the resulting kernel. No projection is used on a new
native source.

For the original lowest scalar branch \(0020\) and ghost branch
\(0103\), an actual nonzero evaluation is obtained on the complete
lowest scalar tensor paired with the literal second scalar mask
4398046517248 and the two ghost masks 246291142017024 and 637534211.
All five rational values agree with direct contraction of the
original restored seeds. Four of the five values are nonzero.
Exchanging the two scalar triples gives exactly the same five
values. The full (large) integer coefficients and input hashes are
permanently recorded in [TOP_EVALUATION_RECEIPT.json](TOP_EVALUATION_RECEIPT.json).

The separate attempted incident-matter control restricted the
complementary scalar to the three colours common to both scalar
triples so that all output terms would remain at the maximal
weight. It found **zero incident reverse candidates**; this is an
empty support test, not a completed matter equation. See successful
run [49238046502](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49238046502).
That attempt is retained, not counted as actual RHS progress.

## Continuation checkpoint

The original input reconstruction for *all* 35 nonempty types is
registered and underway in [run 49238080514](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49238080514).
Its independent native transport control has passed; the all-input
restoration has not yet completed at this checkpoint. Do not
duplicate the restoration while that run is active. Its artifact
includes the exact ghost inputs, scalar inputs and complete hash
receipt. The next driver [ACTUAL_MATTER_ROW.py](ACTUAL_MATTER_ROW.py)
consumes that packet after checking every original ghost digest and
every scalar digest. It tests the actual descendant Ward equations
and full literal matter rows with all 52 possible complementary
scalar colours and all seven active positions, using an independently
written Python word generator and the C++ evaluator. The bounded
candidate order is a weight-displacement cost choice; it does not
remove any source from the eventual complete solve. This driver
has not yet been executed. Failed resource attempts must be retained.

From the repository root:
~~~sh
node algorithms/f4_spectator_syzygy_20261213/old_word_transport_control.js
python3 -B algorithms/f4_spectator_syzygy_20261213/matter_old_replay.py --work /tmp/f4-old-top
python3 -B algorithms/f4_spectator_syzygy_20261213/matter_old_replay.py --all-inputs --work /tmp/f4-old-full
python3 -B algorithms/f4_spectator_syzygy_20261213/ACTUAL_MATTER_ROW.py --packet /tmp/f4-old-full --work /tmp/f4-actual-rows
~~~

The full matter RHS in the compact new nine-scalar coordinate system,
all remaining scalar equations and the full augmented membership
calculation are still open. All 30112 terminal coordinates, both
old homogeneous directions and both composed compatibility rows
remain mandatory. No third- or fourth-differential decision, score
point, physical product, instanton or chaos claim follows.

PR22 already independently accepted the five complete remaining
SU3 second-order zero maps (including the two-prime 2180-order
saturation) and exhausted the level-30 arrow inventory; its
[review](../su3_remaining_orbits_20261213/REVIEW_FIVE_ORBIT_ACCEPTANCE.md)
and [census implications](../su3_remaining_orbits_20261213/REVIEW_CENSUS_IMPLICATIONS.md)
supersede the older partial bounds. No new SU3 calculation is
duplicated here. The canonical ledger and all original gate rules
remain unchanged.
