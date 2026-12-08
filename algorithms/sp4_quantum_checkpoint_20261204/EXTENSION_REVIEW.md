# Independent review of the sixteen-point Cartan extension

Date: 2026-12-04, Asia/Shanghai.

**Accepted as a distinct lower-rank certificate method.** This is a code
and proof review, not acceptance of an uncomputed order-196 minor or of
complete Sp(4) survival. The original four-point experiment remains frozen.
No scientific gate or points are awarded by this review.

Reviewed adapter SHA256:
`e36d21c90c5844b5cfaaa8e4999b0f214f80e2cc23a5a9de42f37852b1b447e7`.
Reviewed plan SHA256:
`6f5772421cd042e19b59950591d46a4a40298a0b1c03148990b9129fa9523f46`.
The plan pins the complete executable, five dependencies and both inherited
recipe checkpoints. The executable checks those pins and the native input
pins before reconstruction; restart pins include the exact plan and code.

## 1. The map and the independent reconstruction

Every production row still starts from a literal rank-four symplectic
Pfaffian identity, applies the same rational highest-weight projector, and
retains its complete native Q0 image. The 384 image functionals are unchanged.
Sixteen Cartan functionals are appended to that same row; image and Cartan
ranks are not added separately. The first four point assignments are exactly
the original four assignments.

Every Cartan assignment is a fixed integral assignment into the diagonal
Cartan of the twelve-dimensional defining representation of Sp(6), with
the original opposite eigenvalues and exterior parity. It is a functional
on the universal trace algebra. It is not asserted to be a faithful Sp(4)
evaluation. Supercommutativity cancels the two ordered terms of Q0 on each
letter; the derivation rule then proves that every such functional kills
every universal boundary. Adding more such functionals preserves this
identity. Neither random genericity nor sampled vanishing proves the identity.

The verification branch reconstructs the source through the separately
implemented 945 crossing-sign perfect matchings, native tuple words, the
independent rational root projector, and the upstream literal native Q0.
It then evaluates every image coefficient through the fixed feature map.
Its Cartan evaluator uses all twelve signed colour entries and dictionary
exterior multiplication, with a loop over all sixteen points. It does not
use the production even-trace shortcut or packed coefficient arithmetic.
The packed module is imported for pins, metadata and atomic JSON writing;
that shared import does not construct the checked coefficients.

For every selected row the verifier compares all 400 entries, not just
the minor entries. It records hashes of both complete native polynomials.
The final determinant uses the independent standard-library elimination.
Projector denominators remain invertible modulo 1000003, so a nonzero
minor gives a characteristic-zero lower rank of the explicitly defined
rational map. Feature collisions can reduce that rank, never increase it.

Fresh convention controls extracted the actual independent dictionary
class from the reviewed adapter and compared it with the packed evaluator:

```text
49 two-letter traces + 2401 ordered pairs of two-letter traces = 2450,
2450 * 16 = 39200 pointwise values compared,
343 complete native three-letter boundaries * 16 = 5488 zeros checked.
```

All comparisons pass, including preservation of the original four points.
These are implementation controls; they do not supply the order-196 rank
certificate or replace the algebraic boundary-annihilation proof.

## 2. The unchanged sufficient criterion

The complete identity dimension remains 311. The independently certified
incoming identity image has rank at least 115. The combined map kills that
image by nilpotence and Cartan boundary annihilation. Therefore an actual
independently reconstructed order-196 minor would give

```text
115 <= dim Q0(I11)
    <= dim ker(combined map on I12)
    <= 311 - 196 = 115.
```

It follows that the combined kernel is exactly Q0(I11). In particular,
an identity that is a universal boundary is already an identity boundary.
Thus H12(I) maps injectively into H12(C), and the complete universal
H11(C)=0 implies H11(C/I)=0. The resulting finite ranks would be

```text
3767 - (132 - 115) = 3750,
5754 - 115 = 5639,
9389 - 3750 - 5639 = 0.
```

**The observed Q0-feature rank 184 is only a lower bound.** Even if the
sixteen-point combined rank reaches 196, it does not establish that the
full Q0 rank on I12 is 184 or that dim H12(I)=12. The additional kernel
of the compressed image map can contain noncycles detected by Cartan.
The sufficient criterion requires none of those stronger assertions.
Likewise, the four-point trial's observed rank 188 does not prove that
188 is its maximum over all possible identity recipes.

## 3. Conditional survival and torsion statement

The integrated survival argument is correct subject to the actual 196-row
certificate and complete independent replay. The only possible positive
incoming page has source (8,3,3;0,0), Y=11. Every higher incoming page has
negative dotted counts. The outgoing first target is acyclic, and the
outgoing second target is Cartan-injective under the explicitly retained
pagewise Cartan-image theorem. Negative flavour counts exclude every later
correction and residual. All homogeneous first corrections are retained.

The torsion statement needs the complete incoming exclusion, not outgoing
closure alone. If a positive hbar power of the completed parent were a
formal boundary, take the earliest coefficient of its proposed primitive.
Before reaching that hbar power, a nonzero classical source class would
give one of the excluded incoming pages. A classical-exact coefficient
can instead be removed by subtracting a full Q-boundary from the primitive.
After finitely many such removals the leading equation would make O0
classically exact, contradicting its inherited certificate. The finite
charge bounds justify this finite argument. The same reasoning excludes a
Laurent-series primitive after multiplying by a sufficiently large hbar
power. Thus the conditional terminal-page statement excludes hbar torsion
and implies nonzero Laurent cohomology in the stated formal complex.

This does not establish an untwisted physical operator comparison or
quantum-product independence. Higher-order remainders of classically exact
product relations can still contain the completed parent. The draft's
explicit quantum-product, instanton, physical and score caveats must remain.

## 4. Final acceptance checks still required

Acceptance requires all 196 independently reconstructed rows and the
nonzero independent determinant, together with the inherited verified
115-row witness and complete character/universal-rank inputs. A final
schema check should also explicitly confirm prime 1000003, length 12,
weight (0,0,8,3,3), 384 image buckets, sixteen points, and source letter
codes 0 through 6. The current reconstruction mathematically fixes these
values, but its verification entry point does not separately assert every
redundant metadata field. This is a validation guard recommendation,
not a reason to change the frozen coefficient calculation.

Until these checks pass, the correct public result is the retained partial
rank and this reviewed method. The score remains unchanged.
