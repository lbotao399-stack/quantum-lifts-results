# Independent bounded review: integer projection and identity-image ranks

## Scope and verdict

Reviewed `integer_projector.py`, `relations_integer.py`, `identity_features.py`,
`extend_image_rank.py`, their literal-action dependencies, and saved feature
minors. Exact reviewed hashes and replay results are in
`integer-projector-review.json`. This review does not regenerate all Pfaffian
recipes, independently recompute all polynomial images, or award a score.

The integer projector preserves the existing primitive native polynomial.
The feature minors certify characteristic-zero rank **lower bounds**. The
targeted extension preserves complete accepted source polynomials. These
statements do not establish a complete incoming cohomology calculation.

## Integer recurrence and normalization

Use the existing code notation: `E`, `F` are one root's raising and lowering
actions, `weight` its weight, and `shift` the existing projector shift. With
the code's `D_0=1` and

\[
D_k=k!\prod_{j=0}^{k-1}(\mathrm{weight}+\mathrm{shift}+j),
\qquad
\frac{D_k}{D_{k-1}}=k(\mathrm{weight}+\mathrm{shift}+k-1),
\]

the recurrence is exactly

\[
\begin{aligned}
&k(\mathrm{weight}+\mathrm{shift}+k-1)
 D_{k-1}\sum_{j=0}^{k-1}\frac{(-1)^jF^jE^j(\mathrm{row})}{D_j}
 +(-1)^kF^kE^k(\mathrm{row})\\
&\hspace{12mm}=D_k\sum_{j=0}^{k}\frac{(-1)^jF^jE^j(\mathrm{row})}{D_j}.
\end{aligned}
\]

`raised` always comes from the original root input; the accumulated result
is never divided during this recurrence. Primitive integer gcd division
and the positive-first-coordinate sign occur only after a complete root.
Subsequent linear root actions preserve proportionality, so final primitive
normalization agrees with `general_highest_projector.py`. The root order,
shifts `(2,3,2)`, dotted action and native signs are unchanged. The cached
flavour action expands every affected letter and performs the same literal
canonicalization as the uncached action. Final raising assertions are extra
checks, not substitutes for the recurrence argument. This implementation
is for integer inputs; its `int(value)` is not a generic rational-input API.

The saved control panel checks every coefficient of eight stored rows,
including first/last rows of four nonempty blocks, rational-projector and
negative-scaling controls, and a nonempty raw identity projecting to zero.
That panel is explicitly not exhaustive saved-recipe regeneration.

## Literal differential, rank certificates and persistence

Both feature paths call the existing `sp3_verify.q_literal`: complete native
Taylor splitting, graded signs, and cyclic/reflection canonicalization.
Every coefficient of the resulting whole polynomial enters one of 512 fixed
signed integer sums. Thus the saved matrix is an integer linear image of the
literal differential. A nonzero minor modulo `1000003` is a nonzero integer
minor and proves the stated rational lower bound. Hash collisions and
feature dependence can discard useful candidates; neither proves dependence
of the full images, an upper rank bound, or a zero cohomology group.

The independently replayed saved minors before the final bounded extension
and support screen are:

| Length | Available identities | Full character deficit | Image lower bound | Determinant modulo 1000003 |
|---|---:|---:|---:|---:|
| 11 | 124 | 132 | 114 | 191133 |
| 12 | 69 | 311 | 68 | 127759 |

The replay used saved integer feature entries, not regenerated full images.
`passed` in these receipts means all available rows were processed; both
`identity_bank_complete` values are false.

The extension retains each selected full source polynomial in its own
hashed gzip pickle. Base rows remain in the hashed original checkpoint;
the output's base references are not standalone copies. A standalone
publication needs those sources or the lossless recipe packet described
below. Complete images are regenerable from the sources and pinned literal
code, although their coefficients are not duplicated in the feature report. Atomic
checkpoints retain completed selected rows; interrupted in-flight work and
up to nine rejected attempts since the previous checkpoint may require
replay. This is not a claim of power-loss-proof logging.

## Conditional completion by nilpotence

Here `I10`, `I11`, `I12` denote the existing finite-colour identity spaces,
of dimensions `16`, `132`, `311`; `Q0` is the existing literal differential.
The separate complete `I10` receipt gives 16 independent `Q0(I10)` images.
If 116 `I11` sources have independent `Q0` images, their union with these
16 closed images is independent: applying `Q0` kills the latter and forces
all 116 source coefficients to vanish. The remaining 16 coefficients then
vanish. Dimension `16+116=132` establishes a complete `I11` basis.

If 195 `I12` sources also have independent outgoing images, the same argument
gives a complete `I12` basis from `116+195=311`. Nilpotence then gives
`dim ker(Q0 on I12)=311−195=116=dim Q0(I11)`, hence zero `I12` cohomology.
This would eliminate finite incoming cohomology using the already certified
zero stable incoming cohomology and the exact sequence of the identity
ideal. It would not determine the outgoing quantum fate.

The split `116+195` is sufficient, not a prediction. If exact incoming
identity rank were instead 114, vanishing at `I12` would require outgoing
rank 197, and `I11` cohomology would have dimension `132−114−16=2`.
Spanning `I11` by the 124 stored rows plus `Q0(I10)` still does not upgrade
feature rank 114 to exact rank 114. That upper bound needs full-image
relations or 18 independent literally closed directions.

## Historical caveats and versioned repairs

1. The executed v1 `relations.py --action differential` decoder reversed
   the exported `(coefficient, word)` order. The reviewed feature and
   targeted paths did not execute it. The current version factors out
   `decode_exported_rows` and correctly decodes coefficient first.
2. The executed v1 `extend_image_rank.py` recorded `original_source_pins`
   but did not compare them during resume. Its successor now calls
   `validate_resume_sources` before accepting resumed state.

`source_snapshots/executed_versions.json` preserves the exact original
files and hashes. Independently checked all archived hashes, the current
coefficient-first export/decode round trip, acceptance of unchanged source
pins and rejection of an altered literal-Q0 dependency pin. These checks
are recorded in `support-screen-review.json`. The source-generation and
mathematical action code were not changed by these repairs.

The compact recipe packet records every retained source's literal recipe,
sorted integer-coefficient digest, full literal-image digest and image
features. The replay path verifies these before producing a **new**
current-version generator checkpoint, retaining historical packet hashes
and selection history. This is scientific polynomial reconstruction;
the old pickle container's bytes are not claimed to be reproduced. This
review inspected that migration path but does not claim an independent
replay of all packet recipes.

The author's final `identity_checkpoint/receipts/restore-controls.json`
records full 16-row I10 restoration and successful current-generator
resume, plus one-row controls for I11 and I12. Independently checked the
control's code, packet and subsidiary-receipt hashes, and matched every
recorded replay source/image digest against its packet entry. These are
16 of 16, 1 of 125, and 1 of 107 replayed rows respectively; the latter
two whole banks are explicitly not claimed restored by these controls.

## Final bounded support screen and current bounds

Independent sampler-only replay exactly reproduces both saved RNG states.
In block 1, the 614 completed attempts are 484 original and 130 extension
attempts. The three fermions occupied the sole long path's vertices
`{0,1,10}` only at zero-based attempts `394,504,604`; all three use content
index 4. Thus nine of the ten contents had never appeared in that role.
This is a coverage gap, not a proof that a missing placement contributes
a new direction.

The fixed follow-up plan has hash
`58b12884401f62cec7ed8dbffcd0cf8a027172b0a6535a6dbd8a94c97ed27108`.
Independently enumerating all 105 pairings of eight labelled scalar
positions, then quotienting by the resulting unordered scalar-pair
multiset, reproduces all 53 registered recipes and their exact round-robin
order. The per-content counts are `12,9,3,9,6,2,3,6,2,1`.
The completed run tested all 53 in `20.207547879` CPU seconds and retained
one new source polynomial.

Independently regenerated that accepted source (2,736 nonzero terms),
recomputed its whole literal image (11,447 terms), and checked the source
and image digests, every signed feature sum, and retained gzip file hash.
No other full recipe was rerun in this review. The final small minors were
recomputed directly from their saved integer entries:

| Certificate | Rational lower bound | Determinant modulo 1000003 |
|---|---:|---:|
| I11 base union with the 16 incoming closed rows | 130 | 869391 |
| I11 union after deterministic support screen | 131 | 573549 |
| I11 outgoing image after support screen | 115 | 367050 |
| I12 outgoing image after bounded extension | 106 | 293530 |

The screen's frozen plan omitted hashes of two transitive helpers.
`executed_versions.json` records their hashes after the run and before
modification, explicitly as retrospective provenance. The archived and
current `digest`/`vector` helper functions have identical syntax trees.
This does not convert the screen into a prospective performance gate.

Using the independently certified identity dimensions, the complete I10
rank 16, and nilpotence gives the exact bounds

\[
115\leq\operatorname{rank}(Q_0:I11\to I12)\leq132-16=116,
\qquad
\dim H^{11}(I)=132-16-\operatorname{rank}(Q_0:I11\to I12)
\in\{0,1\},
\]

\[
0\leq\dim H^{12}(I)
=311-\operatorname{rank}(Q_0:I11\to I12)
       -\operatorname{rank}(Q_0:I12\to I13)
\leq311-115-106=90.
\]

The previously certified stable incoming H11 vanishes; its exact sequence
therefore injects finite incoming H11 into identity H12. The same upper
bound 90 follows, not vanishing. All final checks and hashes are in
`support-screen-review.json`.

No full I11/I12 identity basis, exact I11 outgoing rank, incoming-acyclicity
result, higher quantum differential, or performance milestone is accepted
by this review.
