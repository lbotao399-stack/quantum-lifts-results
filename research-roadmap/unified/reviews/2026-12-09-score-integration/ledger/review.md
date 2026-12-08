# Six-gate integration review

**Accepted within this review:** L-C06, L-C08, L-B07, L-B08, L-B09 and L-D06.
Each contributes one point under the unchanged rubric. This is a review of
published proofs and exact receipts, supported by an independently executed
arithmetic and provenance checker. It is not a fresh reconstruction of the
billions of native coefficients in the historical experiments.

## Immutable inputs and policy

Compared public main `254b238d0ce2b09ae67d0528589caca4405675a7` with public
candidate `5d25d68cb6f429dbe7dd91bab70d427ce432848e`.
The source tests, mapping and baseline have identical Git blobs. All gate
titles, scopes, weights, source tests, prerequisites, resource protocols and
ceilings are unchanged. The candidate's arithmetic is 66 points and 38 of
67 gates. Its eleven additional gates have no missing credited prerequisite.
That arithmetic is a historical ledger check, not approval of all eleven
scientific claims.

The separate calibration review reports that L-G02 used a false-positive
threshold of 1/20 although its original test requires 1/100. This review
does not accept L-G02. Revoking only that gate gives **65 points and 37 of
67 gates**. Acceptance of the other five additional gates is assigned to
the other reviewers.

## Scientific acceptance

| Gate | Complete obligation and evidence |
|---|---|
| L-C06 | Two predeclared complete production windows, G2 and Sp3, include input construction, all spins, complete native maps, proper products and certificates. Five alternating pairs are retained against both a direct trace reference and the faster Python/FLINT control. Every CPU stage sum, schedule, output hash, median and memory inequality was independently recalculated from all 40 raw process records. |
| L-C08 | Group and charges generate a complete SU3 full-jet block and SU4 derivative-free block. The conserved charge interval includes every incoming and outgoing grade; all finite-colour relations, homogeneous corrections and page images are retained. Independent characters and native trace operations agree, interruption/restart digests agree, and four deliberate corruptions per group are rejected. |
| L-B07 | The unsigned character retains cancelling parity pairs. All 27 dominant flavour weights and eleven spin entries per group are present: 171 nonempty Sp3 blocks and 170 G2 blocks. The exact native boundary upper bounds and independent stable proper-product lower bounds meet in every block. All 594 recorded rank identities and flavour-dimension sums were independently recalculated. |
| L-B08 | The search and known-family inventory were frozen before construction. Candidate-free screening finds the SU4 nine-letter rectangle. Independent coefficient functionals on the full 4542-dimensional finite target prove closure of its 11758-term rational trace. A nonzero Cartan coefficient separates it from boundaries, stable classes, all proper products and both translation parents. All 20 matching auxiliary inventory slots remain accounted for. |
| L-B09 | Independently reconstructed adjacent minors and the rational primitive give the complete negative-parity rectangle at colours 3 through 7. Two-colour conjugation is inner. At seven colours all three adjacent cochain dimensions equal stable rank, and surjective restriction proves the entire higher-colour tail. Three separately registered held-out ranks, 5, 6 and 7, agree. |
| L-D06 | The correction solver recursively retains every homogeneous parameter; nonnegative native degrees supply the finite cutoff. Native first/third-order controls give -3 and 8640. The complete allowed fifth-order case includes all bare operations, including a nonzero Q5, all 3936 correction variables, 100524 equations and every lower-page parent. Exact rational null vectors and the independent modular rank give 3936-3906=30. All six suffix decisions are retained. |

The independent arithmetic gives

\[
45649529-22740140-22740140=169249,
\qquad12056734-6017404-6017404=21926.
\]

Both complete level-30 cohomologies are exhausted by stable proper products.
For the new SU4 family the middle multiplicities at colours 3,4,5,6,7 are

\[
141-108-33=0,\quad720-470-249=1,\quad
1081-649-432=0,\quad1131-666-465=0,\quad1133-666-467=0.
\]

The mathematical proof review retains the published finite-colour invariant
theory, native differential conventions, and formal quantum-kernel hypotheses.
It does not convert formal survival into an untwisted physical or
nonperturbative protection claim. Previously executed native tests and
timings are reviewed receipts, not newly performed experiments.

## Exact pins and reproduction

`sources.json` lists the immutable repository commit, path, Git blob hash,
SHA-256 and byte count of every arithmetic input and proof document actually
read. `inputs/` and `proof-snapshots/` retain their exact bytes. The primary
six-gate evidence pins are:

| Gate | Scientific commit |
|---|---|
| L-C06 | `7ea4af6b5b5eb9c03697defd141163959522082e` |
| L-C08 | `3bc2749e95ae9d510ce84c7fd802a363a40bb99c` |
| L-B07 | `0872887c084d54c90a8d8cc6b5fc73decd67c2e8` |
| L-B08 | `e25999b7d64585d48696d4710bf41a9425d5aa71` |
| L-B09 | `41f84cb97974c26c0c6fbeeefb50176c8fdee944` |
| L-D06 | `bb3ac76a76bfc36c66e8b5c25fe1131e17b01fcf` and `70d3bcf9f60e05b2aeba2776a5f4a2133cc50b45` |

The earlier interactive arithmetic checks have been preserved as the
standard-library verifier below. It was executed successfully, exit status 0:

```sh
python3 verify_arithmetic.py --out review.json
```

To authenticate the inputs from their original git objects instead:

```sh
python3 verify_arithmetic.py --repository /path/to/full/public/clone \
  --out /tmp/six-gate-review.json
```

Only the requested output is written. No repository reference, index, source
file or score ledger is changed by this review.

## The remembered score above 62

The complete public scorecard history of the candidate contains 29 changes.
The first 62-point entry is commit
`4fa872a3a3410c8e68fb8a7b14c88a4252e8133a`, **December 6, 2026,
18:28:36 Asia/Shanghai**: 62/100 and 34/67 gates. Its immediate parent
`04ab496f850ca933408bafb5d440bee4ad90d7b8` has 61/100.

The first score strictly above 62 is
`ff28e72f65338b990ddd67b69daf9d7b5350e2ff`, **December 7, 2026,
12:19:15 Asia/Shanghai**: 63/100 and 35/67 gates. The first 65-point entry is
`b7cbc025d78c0f24d8cbd66197a78c8e6aaef37d`, **December 7, 2026,
18:25:28 Asia/Shanghai**: 65/100 and 37/67 gates.

These are the same unified rubric, on the public unmerged continuation.
They are not retired-rubric totals. `score-history.json` records the complete
returned commit list, exact scorecard blobs and dates; `history/` preserves
their bytes. The arithmetic verifier authenticates these records as well.
Historical score publication does not validate the subsequently identified
L-G02 calibration mismatch.
