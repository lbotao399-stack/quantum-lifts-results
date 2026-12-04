# Complete Sp(4) second-residual target: Cartan injectivity

Date: 2026-12-04, Asia/Shanghai.

**Result:** in the complete native flavour-highest, dotted-spin-singlet sector
`(5,0,0;3,3)_10`, classical cohomology has dimension **26** and Cartan
restriction is injective on that entire cohomology. Under the already adopted
pagewise Cartan-image theorem, no nonzero induced quantum differential can
land in this target. In particular, if the new Sp(4) parent survives `d1`, its
outgoing `d2` is zero for every allowed first-correction choice. This result
does not yet decide the parent's `d1` or its complete incoming channel.

The manuscript's notation, trace, divided-Taylor basis and normalization are
unchanged. Native machine arrays list dotted entries first, so the weight in
the code is `(3,3,5,0,0)`. The integer superscript below is letter length.

## Exact complete dimensions and maps

The complete source and target character dimensions are reconstructed as

```text
dim C10 = 1451,
dim C11 = 227.
```

The incoming classical rank in this same weight is the previously certified
Sp(4) outgoing rank from length nine,

```text
rank(Q0:C9 -> C10) = 1198.
```

Its complete rational argument and native minor are retained in
`../fortuitous_duals_20261123/rank_persistence/README.md`,
`sp4_outgoing_rank.json` and `sp4_outgoing_minor.npz`. This is inherited evidence;
the current execution does not call it a newly constructed incoming minor.

The current constructor generates all **1455** stable highest-weight source
rows, using every derivative distribution and all exact raising equations.
It applies `Q0` to every row, verifies nilpotence, independently reimplements
the literal differential and raising checks, and evaluates the images on
actual eight-dimensional symplectic matrices with Grassmann coefficients.
The finite source dimension is 1451: the four finite trace relations are
retained automatically by actual finite-colour evaluation.

A nonzero minor of order 227 proves

```text
rank(Q0:C10 -> C11) >= 227 = dim C11.
```

Thus the outgoing rank is exactly 227, and

```text
dim H10 = 1451 - 1198 - 227 = 26.
```

## Complete Cartan-injectivity proof

Apply the two maps `Q0` and Cartan restriction simultaneously to a source
cochain. The combined map takes every one of the 1455 source rows to its full
native differential evaluations together with its Cartan evaluations.

Every classical boundary lies in its kernel:

```text
Q0(Q0 X) = 0,
Cartan(Q0 X) = 0.
```

The second identity holds coefficientwise, because all colour commutators
vanish on the Cartan, with the original Grassmann signs retained. Therefore
the combined map has rank at most

```text
1451 - 1198 = 253.
```

The constructor finds an actual **253-by-253** minor with

```text
determinant = 217073 modulo 1000003.
```

Its entries are evaluations of literal integral/rational native cochains on
integer symplectic and Cartan matrices. A nonzero determinant modulo this
prime is a characteristic-zero rank lower bound. Hence

```text
rank(Q0,Cartan) = 253,
dim(ker Q0 intersect ker Cartan) = 1451 - 253 = 1198,
ker Q0 intersect ker Cartan = im(Q0:C9 -> C10).
```

This proves injectivity on all 26 cohomology directions. The Cartan matrix on
the whole cochain space has rank 31; that number is not misidentified with
the cohomology dimension. Its directions already detected by `Q0` must first
be removed, which is exactly what the combined-map rank accomplishes.

No random zero is used as a polynomial identity. No evaluation frame is
assumed injective. Only a nonzero minor and complete character/rank bounds
are used. All finite identities, classical boundaries and homogeneous
cohomology directions remain present.

## Independent decisive replay

`verify_last_target.py` reconstructs all **64009** entries of the selected
253-by-253 minor using a separate Python matrix/exterior-algebra evaluator.
It never calls the production C++ word-contraction kernel. It independently
applies literal `Q0`, checks all three raising equations and nilpotence for
all 253 selected rational source polynomials, then recomputes the exact
modular determinant and complete matrix hash. The result agrees with the
constructor. The actual input matrices and their deterministic seed rules
are shared; contraction and differential implementations are independent.

| Run | CPU seconds | Peak RSS, KiB |
|---|---:|---:|
| Complete construction | 7.543395641 | 123516 |
| Independent selected-minor replay | 6.313809438 | 66560 |

The self-contained certificate is `last_target_work/certificate.json.gz`;
the independent receipt is `last_target_work/independent.json`. The constructor
pins its source inputs in the certificate and registration. Temporary caches
and compiled libraries are not scientific inputs.

## Consequence for the outgoing quantum obstruction

The native Sp(4) parent has weight `(7,2,2;1,1)` and length eleven. Its only
possible outgoing orders are one and two. After a full first correction, the
second residual is

```text
Q1 O1 + Q2 O0 in (5,0,0;3,3)_10.
```

The existing manuscript's `prop-cartan-image-vanishing` says that every
induced perturbative image in the stated multi-trace complex has zero Cartan
restriction. Its exact source and scope are audited in
`../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md` at manuscript commit
`dce551d92bb68944579064e256fbc07a797deca6`. This theorem concerns the full
perturbative maps and their complete lower-page quotients, not a bare `Q2`
term. The present argument explicitly depends on those already adopted
full-kernel and formal-comparison hypotheses.

Injectivity on classical target cohomology first excludes any incoming
`d1` image there. Thus its second page is a subspace of the same classical
target, with injective Cartan restriction. Any induced `d2` image is both
in that subspace and Cartan-zero, so it must be zero. This conclusion holds
for every allowed homogeneous first-correction class; no one correction is
frozen and no source direction is omitted.

The certificate concerns the stated even-highest-weight sector. The full
quantum differential is equivariant for the even flavour and dotted-spin
actions, and the parent **class** is highest weight by its existing proof.
An equivariant highest-weight projection therefore places its obstruction
in this target. This does not assert that the original 47330-term parent
cochain itself obeys literal highest-weight equations, nor extend the
certificate to an uncomputed full weight-space block.

The classical odd transport is not invoked as a quantum symmetry. The
literal `Q1` obstruction to that shortcut remains valid. No quantum-corrected
odd action, full parent survival, physical protection or score increment is
claimed by this packet alone.

## Reproduce

From the repository root, with NumPy, SciPy, python-flint0.9.0 and C++17:

```sh
python -B algorithms/sp4_outgoing_20261204/last_target.py --work NEW_LAST_TARGET
python -B algorithms/sp4_outgoing_20261204/verify_last_target.py \
  NEW_LAST_TARGET/certificate.json.gz --out NEW_LAST_TARGET/independent.json
```
