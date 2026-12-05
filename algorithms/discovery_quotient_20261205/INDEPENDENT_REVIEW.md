# Independent review of the complete relative-image discovery algorithm

## Mathematical verdict

The exact identity in `PROOF.md` is valid for complete stable and finite
complexes with surjective chain specialization:

\[
H^Y(C_{\mathrm{finite}})/\operatorname{image}H^Y(C_{\mathrm{stable}})
\cong
(Q_0(V)\cap J)/Q_0(I).
\]

The proof retains all finite boundaries. A finite boundary lifts to a
stable boundary because specialization at the preceding degree is
surjective; nilpotence puts that boundary in the stable cycle subspace.
Consequently quotienting by the image of stable cohomology removes finite
boundaries without requiring the predecessor rank or stable acyclicity.

The implemented single-flavour domain `(a,b,m,0,0)`, `a>=b>=0`, has exactly
`m` even letters and `Y-m` odd letters. Thus the single fermion-degree
frame is the complete degree block in this domain. Mixed flavour is
explicitly rejected. The symplectic invariant-theory trace generation and
the exact even highest-weight functor supply the required surjectivity.

The stable image rank is a complete rational rank. Modular minors for the
subtracted ranks are used as lower bounds; exact closed representatives
and rational separating functionals saturate the resulting upper bound.
No modular zero is treated as a rational identity.

## Independent implementation and completed panel

`independent_review.py` does not import the producer. It reconstructs
literal native `Q0`, all raising equations and charge assignments, computes
characters by actual rim-strip removal, and proves all formal basis and
stable-image ranks using FLINT on every independently discovered support
component. It checks the exact determinant of each original selected
component minor. Native finite frames are rebuilt with the historical
modular evaluator and its independent NumPy controls, rather than the new
integer-trace backend.

All finite source identities are reconstructed from their rational basis
coefficients, proved independent, and checked on the entire complete
finite frame with bounded integer/CRT arithmetic. All representative
derivatives are reconstructed literally. Every detector is paired exactly
with every identity derivative and representative derivative. Distinct
CRT primes are required.

At weight `(3,3,5,0,0)`, all four registered known controls passed:

| Group | Source length | Exact quotient calculation | Full native frame coordinates | Bounded CRT-zero coordinates | Independent wall / ns |
|---|---:|---:|---:|---:|---:|
| Sp(3) | 8 | `1672 - 1607 - 65 = 0` | 14,432,246 | 499,005 | 90,939,654,196 |
| Sp(3) | 9 | `1198 - 1081 - 116 = 1` | 9,581,285 | 1,463,970 | 85,774,773,007 |
| Sp(3) | 10 | `228 - 186 - 42 = 0` | 1,906,263 | 891,576 | 47,246,958,471 |
| Sp(4) | 9 | `1198 - 1198 - 0 = 0` | 10,348,105 | 0 | 107,347,884,350 |

The positive Sp(3) length-9 class has exact detector pairing matrix `[1]`.
Each row in the table is a fresh independent review, including full
character dimensions and literal differential reconstruction; none is a
comparison of a supplied target answer alone.

## Findings, repairs, and provenance

The first Sp(4) length-9 construction exposed an inherited shape loss when
an empty kernel was converted through a list-based matrix constructor.
The failed run is retained. The repaired producer first proves that the
complete stable image specializes injectively when its finite rank equals
its exact stable rank. Its intersection with outgoing identities is then
zero, so no kernel matrix needs to be constructed. The repair is exact,
including the zero-stable-image case. The fresh repaired Sp(4) packet
passed the full independent review above.

The three original Sp(3) receipts retain their executed producer pins.
`source_snapshots/executed_initial_sources.tar.gz` preserves those bytes.
The checker authenticates a changed source against its exact archived path
and receipt hash, checks the archive against its manifest, and never
substitutes current bytes for an old executed hash.

The initial Sp(3) length-8 and length-9 checker itself is preserved as
`source_snapshots/independent_review_initial.py`; its snapshot metadata
pins the original completed reviews. Their supplementary review receipts
add archive authentication, distinct CRT-factor checks, and complete
certificate-field consistency without changing either original review.

The constant unit and the stable trace-square boundary controls both have
finite source dimension one, zero outgoing space, and zero fortuity.
Four unsupported-domain inputs reject explicitly. Their exact checks are
recorded in `BOUNDARY_REVIEW.json`.

## Additional exact consequence

`review_overlap.py` verifies literal equality of the shared complete bases
and combines the three independently certified Sp(3) maps. It checks
`Q0=0` on all 228 stable length-11 rows and independently confirms empty
length-12 spaces. The exact cohomology sequence has dimensions

\[
0\longrightarrow1\longrightarrow16\longrightarrow29\longrightarrow14\longrightarrow0
\]

and successive map ranks `(0,1,15,14,0)`. Thus identity cohomology at length
10 has dimension 16, while only one direction is the length-9 connecting
image. The other 15 map to stable classes that vanish under specialization.
All 14 finite length-10 classes admit stable closed lifts. Full arithmetic
and packet hashes are in `OVERLAPPING_PANEL_REVIEW.json` and
`OVERLAPPING_PANEL.md`.

## Scope

These results certify the complete classical fortuitous quotient in the
registered single-flavour native domain. The four tasks are known controls;
they do not establish a new primitive class, a quantum lift, a new-family
discovery, an end-to-end performance threshold, or an additional score.
The overlapping ordinary-cohomology conclusions use the complete adjacent
maps and are recorded separately; the individual generic quotient
constructor never assumes those conclusions as input.
