# Independent complete SO(19) ordered relation review

Reviewer: `/root/chaos_calibration`, GPT-6 Astra Pro, 2026-12-11.

**Accepted scope:** the complete 56-row finite-relation image in the stable
ordered flavour-singlet quotient at dotted-first weight `(6,6;4,4,4)` and
length 24. Its exact rank is **3**, with **53** homogeneous relation
directions. This does not decide the source first image or any higher
differential, and does not identify the raw finite-relation rank with the
ordered image rank.

## Complete native coefficient replay

The reviewer executed `replay_literal_relations.py` separately. It evaluates
every entry using the original literal `DressedRelation.raw` trace-log
recurrence and `commuting_log`, with all multiset orders, odd-marker signs,
auxiliary entries, the one-half trace-log coefficient, and repeated-trace
factorials. It does not import `CommutingTransfer` or its determinant-log
shortcut.

The replay authenticated the independently reviewed complete scalar frame:

- Full ordered coordinates: `59169`.
- Injective scalar-invariant coordinates: `211`.
- Exceptional native recipes: `56`.
- Exact rational comparisons: `56 * 211 = 11816`.
- Mismatches: `0`.
- Process exit: `0`.
- Every recorded mathematical source hash was unchanged during execution.

The shared inputs are the native Pfaffian path catalogue, determinant
contraction, marker conventions and spectator normalization. The replay is
an independent evaluation of the determinant-transfer shortcut, not an
independent derivation of those common definitions.

## Independent rational rank and complete homogeneous freedom

`verify_relation_image.py` imports no producer module and uses Python
`Fraction` arithmetic rather than the producer's FLINT elimination. It
independently reconstructs all eight exceptional recipe types and their
56 components, checks every Pfaffian degree, authenticates the entire
literal replay, and recomputes the row rank.

All row and coordinate indices below are the zero-based packet indices.
The independent rows are `[1,9,18]`; the minor uses frame columns
`[0,4,11]`, corresponding to full ordered columns `[5782,5000,6276]`:

\[
\det\begin{pmatrix}
-38400&-19200&-24000\\
-225600&-156000&-64320\\
76800&60000&8640
\end{pmatrix}
=-1692057600000\ne0.
\]

The reviewer independently solves for the coefficients of every row in
those three rows and checks all `56 * 211 = 11816` exact row-span
residuals. Every residual is zero, providing the rank upper bound that
matches the displayed lower bound.

For each of the other 53 rows, its unit coordinate together with the
negative solved coefficients gives a homogeneous relation. The reviewer
checks their distinct unit free coordinates and all
`53 * 211 = 11183` exact homogeneous residuals. They are independent and
exhaust the full homogeneous relation space.

In particular, every one of the 211 coordinates satisfies

```text
row 54 = (-5/4) * row 1 + (1/2) * row 9 + (3/2) * row 18.
```

This is recorded explicitly in `relation-image-review.json`.

## Why the 211-coordinate test covers all 59169 coordinates

The root reviewer authenticated the entire scalar-raising kernel, including
all 234 trace-signature blocks, every rational raising equation and the unit
free-coordinate identity. The frame therefore restricts injectively to all
211 listed coordinates. No balanced dotted component is removed.

`ORDERED_RELATION_PROOF.md`, section 5, supplies the necessary native
normalization and covariance bridge: every scalar occurrence couples to a
row of the same marker matrix; the determinant-fourth contraction makes
every complete native relation scalar invariant; repeated-trace factorials
are precisely ordinary exponential coefficients. Hence every relation row
belongs to that authenticated complete kernel. Equality on all 211 frame
coordinates is consequently equality on all 59169 ordered coordinates.

The complete eight-core presentation additionally uses the whole-weight
second-fundamental-theorem path bound and the scalar completeness argument
in `ORDERED_RELATION_PROOF.md`. The earlier 155-coordinate bilinear chart
does not enter this rank conclusion. The raw terminal relation inventory
and the complete source-image calculation remain separate obligations.

## Reproduction and immutable file identities

From the repository root, with assertions enabled:

```sh
python -B algorithms/higher_lifts_20261211/replay_literal_relations.py --frame algorithms/higher_lifts_20261211/so19-flavour-frame-efficient.json.gz --optimized algorithms/higher_lifts_20261211/so19-complete-relation-image.json.gz --out algorithms/higher_lifts_20261211/so19-literal-relation-replay.json.gz
python -B research-roadmap/unified/reviews/2026-12-11-higher-lifts/verify_relation_image.py
```

Both reviewer commands exited zero. Replaying the native evaluator can
change its timing fields and thus its compressed receipt hash; its complete
coefficients must still agree exactly.

| Artifact | SHA-256 |
|---|---|
| Complete relation packet | `7c6fd27d221531fbbceb637f28352753d0d2cf42b73a31984c758cf7fe36876e` |
| Literal all-entry replay | `a576f918d49fcbb427f7fa1c63d163ef15dc7693dcddd50a270bf5c69c498339` |
| Complete efficient scalar frame | `52c0d60b59d5bd68261284775b1c581327ffc324e06f6d7ec509a70059c86e2d` |
| Independent efficient-frame review | `a5ee270b53bbbc9ef9f1d44a619f811c2c8617b3a6af7282ab7073ded7b46934` |
| Independent rational rank checker | `f2e91d98ddc01864fb6bef1cebbd54ab31a9ce497eb7932fa31f7de9c0b47a53` |

Signed scope: complete ordered finite-relation rank and homogeneous freedom
accepted; **no source first-image or higher-differential decision is made**.
