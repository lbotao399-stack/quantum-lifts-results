# Frozen Hall–Littlewood product test for L-F05

2026-12-12 UTC. Parent scientific snapshot `2f866a3dcecd739dc787a1879327c1d21d1b403e`.
The question is whether three independent pair products of nonscalar
survivors and their common triple survive, and which physical radial
coefficients represent them. No outcome has been computed in this trial
before registration. This is a product test on a protected subring,
not a discovery trial or a search for a positive higher differential.

## Complete window and basis convention

Use undeformed four-dimensional SU(4) N=4 SYM with the repository's
canonical physical letters as in `algorithms/physical_block_20261124`.
Take every charge of a word in the first scalar and the first positive
dotted gaugino, with scalar count 0 through 6 and gaugino count 0 through 3
independently. Equivalently the dotted-first native charges are
`(a,0;n,0,0)` of length `a+n` in this rectangle. Include every competing
physical slot, every native boundary and positive-order incoming channel,
including sources outside the rectangle. Keep traces in the defining
representation. No translation quotient. Use the four-dimensional
separated chiral product in a Schur frame parallel transported along the
weak-coupling ray from the full leading harmonic states. This frame is
fixed by the physical two-point connection, independently of the
multiplication table. No fixed minimal-subtraction coefficient for other
operators is sought.

The proposed full list of generators consists of
`Tr((gamma^1)^k)` for k=2,3,4 and
`Tr(lambda_+ (gamma^1)^k)` for k=1,2,3. Test completeness, every word,
all ordered binary products and all associativity tests within the
window. Compute all radial mixing matrices in these coordinates,
including the removal of classical boundaries before taking the
weak-coupling limit of protected three-point coefficients. Keep all
cross-factor graphs or give exact exclusions. Tree multiplication by
itself does not pass.

## Predictions fixed before native computation

| Ordered gaugino-trace exponents | (a,n) | Predicted first incoming differential | Predicted class |
|---|---|---|---|
| 1,2 | (2,3) | none at any positive order | nonzero |
| 1,3 | (2,4) | none at any positive order | nonzero |
| 2,3 | (2,5) | none at any positive order | nonzero and independent of the scalar-dressed (1,2) product |
| 1,2,3 | (3,6) | none at any positive order | nonzero in both bracketings |

Predict an exterior algebra on those three odd generators over the
scalar polynomial algebra in the window, with no other relations.
Predict a strictly positive norm loss under removal of boundaries for
at least one of the four displayed raw products. Verify independently
in native finite colour, including full trace identities. An unresolved
physical comparison, a missing mixing row or an incomplete source
exclusion prevents credit. Preserve failed predictions.
