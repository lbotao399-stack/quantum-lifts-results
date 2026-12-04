# Independently checked overlapping Sp(3) complexes

`C_stable`, `C_finite`, and `I` refer to the complete stable complex, finite
complex, and finite trace identity kernel in `PROOF.md`; `H` is ordinary
cohomology of the indicated complex. Superscripts are the native length.
All dimensions and ranks below are over the rationals, at native weight
`(3,3,5,0,0)`.

The independently reviewed packets at source lengths 8, 9, and 10 use
literally identical complete stable bases at their overlapping lengths.
Their ranks give:

| Complete cohomology | Explicit calculation | Dimension |
|---|---:|---:|
| `H^9(C_stable)` | `2870 - 1672 - 1198` | 0 |
| `H^9(C_finite)` | `2689 - 1607 - 1081` | 1 |
| `H^10(I)` | `174 - 116 - 42` | 16 |
| `H^10(C_stable)` | `1455 - 1198 - 228` | 29 |
| `H^10(C_finite)` | `1281 - 1081 - 186` | 14 |
| `H^11(I)` | `(228 - 186) - 42 - 0` | 0 |

The last outgoing rank is exactly zero: every allowed native letter has
total charge at least one, whereas the total charge is 11. No length-12
word exists. Independently, literal `Q0` vanishes on every one of the 228
complete stable length-11 basis rows, and the literal character checker
finds empty finite and stable length-12 spaces.

The short exact sequence of complete complexes therefore gives the exact
cohomology segment

\[
0\longrightarrow H^9(C_{\mathrm{finite}})
\longrightarrow H^{10}(I)
\longrightarrow H^{10}(C_{\mathrm{stable}})
\longrightarrow H^{10}(C_{\mathrm{finite}})
\longrightarrow0.
\]

Its dimensions and nontrivial map ranks are

\[
\text{dimensions:}\qquad
0\longrightarrow1\longrightarrow16\longrightarrow29\longrightarrow14\longrightarrow0,
\qquad
\text{successive map ranks: }(0,1,15,14,0).
\]

The connecting image has dimension 1 because `H^9(C_stable)=0`.
Consequently the identity-to-stable map has rank `16-1=15`. Stable
specialization then has rank `29-15=14`, exhausting finite cohomology.
Thus 15 stable classes vanish under specialization at length 10, and all
14 finite length-10 classes admit stable closed lifts.

These facts distinguish identity cohomology from fortuity:
`dim H^10(I)=16`, while the complete length-9 fortuitous quotient has
dimension 1 and the length-10 fortuitous quotient has dimension 0.
Stable acyclicity at length 9 is derived here from the complete ranks; the
generic quotient algorithm does not assume it, and length 10 explicitly
has 29 stable cohomology classes.

`OVERLAPPING_PANEL_REVIEW.json` pins all three independently reviewed
packets, verifies shared bases and literal boundary vanishing, and records
every subtraction. Reproduce after extracting the three certificate packets:

```bash
python algorithms/discovery_quotient_20261205/review_overlap.py \
  --packet-root /absolute/path/to/quotient-runs \
  --output /absolute/path/to/overlapping-panel-review.json
```

This is an exact consequence of the validated known-control panel. It
does not assert a primitive quotient, quantum lift, novel discovery, or
additional score award.
