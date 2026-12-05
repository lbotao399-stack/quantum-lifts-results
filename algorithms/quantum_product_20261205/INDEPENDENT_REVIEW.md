# Independent scientific review of the product-mixing packet

Date: 2026-12-05. Reviewer: an agent separate from the author of
`verify_mixing.py` and `PROOF.md`.

## Decision

Accept the stated **native algebraic direction, complete Cartan
certificates, raw free Wick norms, and finite-coordinate-change example**,
with the explicit scope correction in [SCOPE_AMENDMENT.md](SCOPE_AMENDMENT.md).
The packet does not establish an interacting physically protected or
harmonic operator, nor a physical coincident-product coefficient in a
fixed minimal-subtraction dictionary. L-F05 remains open and the score
change is zero.

No existing packet file was edited. The reviewer authenticated all six
files listed in the original manifest and all six documentary inputs in
`REGISTER.json`. The pinned manuscript at
`dce551d92bb68944579064e256fbc07a797deca6` was separately read for its
marked-product bound and finite-redefinition theorem. The local older
manuscript snapshot was not substituted for that pin.

## 1. Independent exact computation

`independent_review.py` imports no producer function and does not rerun the
producer. It expands every colour coefficient of the five literal Gram
determinant terms in the actual adjoint dimensions21,28,36. The resulting
occupation polynomials contain respectively27930,68796,149940 monomials.
For each monomial it sums the square of its coefficient times the exact
bosonic occupation factorial. This directly reconstructs the complete
full-colour scalar norm; it uses neither the producer's288 contraction
graphs nor its three-by-three determinant-minor decomposition.

The separate fermion computation repeatedly multiplies the original
bilinear in a bitmask exterior algebra, testing overlap and calculating
every Grassmann reordering sign. It retains210,3276,7140,58905 monomials
for the four cases. The constant coefficients2,6,6,24 are outputs of this
iteration, rather than factorials inserted into a norm formula.

| Target | Scalar norm from full-colour expansion | Fermion norm from direct exterior multiplication | Product norm |
|---|---:|---:|---:|
| SO7, p4 | 191520 | 840 | 160876800 |
| SO8, p5 | 471744 | 117936 | 55635600384 |
| SO9, p5 | 1028160 | 257040 | 264278246400 |
| SO9, p6 | 1028160 | 33929280 | 34884728524800 |

For example, the independent scalar contributions at dimension36 are

```text
occupation factorial1: 171360
occupation factorial2: 514080
occupation factorial8: 342720
total:                  1028160
```

This confirms the formula in the packet without using that formula in
the actual full-colour calculation. Scalar and gaugino oscillators are
distinct species, so the product of the two norms is valid. The adopted
trace-orthonormal compact colour basis and canonical scalar/gaugino
single-letter radial norms1 are the existing conventions; no field or
trace rescaling is introduced by this review.

The same independent polynomial and exterior implementations use the
original Cartan trace factor `-2` to rebuild all63,336,336,84 complete
Cartan terms. Every coefficient matches the exported packet. The selected
coefficients are exactly `-64,384,384,-3072`. The independent calculation
also verifies that the original `S^p` has zero Cartan polynomial in all
four cases.

The exact check completed with process CPU2698367565ns and peak RSS
45953024 bytes, under its30-second CPU and512MiB address-space limits.
The source hash, original input hashes, complete polynomial hashes,
monomial counts, norms and resource receipt are retained in
`INDEPENDENT_REVIEW.json`.

## 2. Charges and highest-weight statement

The added polynomial contains six positive-weight scalars, two of each
flavour, and `2p-4` highest-R-weight gauginos. Its physical energy is
`6 + (3/2)(2p-4) = 3p`; each of the three R charges is
`2 + (1/2)(2p-4) = p`. It is even and Lorentz scalar. Its native weight
`(p-2,p-2;2,2,2)` and length `2p+2` correctly differ from the Taylor/letter
slice of `S^p`, even though the physical charges agree.

The Gram determinant transforms by the square of the determinant of a
scalar-flavour change, hence is annihilated by all SL3 raising and lowering
operators. The trace gaugino bilinear is a dotted-spin singlet because its
colour form is symmetric while the two equal-spin gaugino coefficients
would be antisymmetric. These are full polynomial arguments; they do not
infer a full highest-weight property solely from a sampled Cartan point.

For SO6 R symmetry, the positive roots `e_I+e_J` annihilate each of the
positive scalar weights and the gaugino weight `(1/2,1/2,1/2)`: the raised
weight is absent from the corresponding vector or spinor representation.
The remaining positive roots are the flavour raising operators. This
proves the claimed highest SO6 weight `(p,p,p)` for the displayed raw
polynomial. It does not prove superconformal harmonicity or diagonalize
the interacting physical mixing block.

The ordinary basis extension in the finite-redefinition example may be
taken on the highest-weight multiplicity space and extended to its full
SO6 representation by lowering operators, since the two copies have the
same highest weight. Compact-group complete reducibility supplies a
complement. Thus preserving the full R representation is compatible
with the example; no symmetry-breaking mixing is required.

## 3. Literal closure and the nonzero class

Every constituent is a first scalar or first gaugino jet. Its tree action
is the gauge commutator, which vanishes on the invariant polynomial.
The native positive-order fan on `n+1` such inputs decreases component
degree by `3n`; the available input degree is at most `n+1`. The upper
bound `1-2n<0` therefore excludes every positive order. Literal native
closure follows, independently of the norm computation.

The displayed factors contain no `b` or `beta`. The precise marked-product
bound in the pinned manuscript therefore sets every positive-order native
marked product graph to zero. Its products here are literal products in
that prescription. This is not a proof about a different physical normal
product prescription.

Cartan restriction annihilates every tree boundary. The complete nonzero
Cartan polynomials consequently certify genuine classical nonexactness,
and also show independence from the Cartan-invisible original target.
Exclusion of later incoming boundaries and hbar torsion still uses the
already adopted **pagewise Cartan-image theorem**, exactly as stated in
the packet. The review adds no untwisted physical comparison hypothesis
and does not remove those existing formal hypotheses.

The positive raw free Wick norm is consistent with nonzero polynomial
data, but by itself it would not even prove classical nonexactness:
nonzero boundaries also have positive cochain norm. Here nonexactness is
provided by the Cartan certificate. The norm of a physical harmonic
representative would require the complete metric and boundary/mixing
projection; the listed raw norms are not that uncomputed quantity.

## 4. Finite-coordinate change and fixed minimal subtraction

The SO7 example sends the original `S^4` coordinate to itself plus the
specified hbar-squared direction, fixes that direction and lower charges,
and acts as the identity on a complement. The two coordinates are
independent. Hence the off-diagonal part squares to zero and its inverse
is exactly the identity minus that hbar-squared term. Locality, parity,
the unit and physical gradings are retained.

The manuscript's finite-redefinition theorem transports both `Q` and the
product. Applied to the known relation with coefficient`-3`, its added
term is exactly `-3*hbar^3` times the new direction. Nilpotence and the
product Ward identity are transported identities. This constructs two
coordinate descriptions compatible with the same leading constraints;
it does not change the intrinsic quantum ring or create a new physical
quantization.

It is essential that `Q` and the product are transported together. This
is not the assertion that the same arbitrary added term is allowed while
simultaneously holding the native marked prescription, the native
homogeneous Taylor grading and a fixed physical minimal-subtraction
dictionary unchanged. The example expressly changes the coordinate
conversion and does not preserve the extra native Taylor/letter slice.

The accepted F-D02 comparison is the specified USp4 quadratic channel.
It does not supply this SO7 level24 product conversion. Once a complete
physical minimal-subtraction dictionary is fixed, that conversion has a
definite value. The example proves that the presently stated Ward and
leading comparison data do not determine it; it is not permission to
alter the fixed scheme. Neither its zero value nor its nonzero value is
computed in this packet.

## 5. Publication scope

The numerical and native claims are accepted with no detected error.
The words “protected physical mixing direction” in the frozen prospective
task description exceed what the completed calculation establishes if
read as an interacting protection claim. The accompanying
`SCOPE_AMENDMENT.md` explicitly limits that label without rewriting the
original registration. The conclusions elsewhere in the proof already
retain the relevant distinctions.

The publishable result is a concrete formally closed, classically
nonexact same-physical-charge direction; its formal non-torsion statement
uses the existing manuscript theorem, and its complete **raw free**
physical norm is exactly computed. The interacting physical product
dictionary, its fixed-MS coefficient, the complete harmonic mixing block
and all remaining L-F05 conditions remain open.

Reproduce this separate review from the repository root:

```sh
python3 -B algorithms/quantum_product_20261205/independent_review.py
```

The scientific results and polynomial hashes are deterministic. Only
resource measurements change on replay.
