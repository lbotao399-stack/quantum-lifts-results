# Independent SO(19) frame and relation review

The accepted statements below concern the complete ordered first target of
the existing SO(19), tenth-power, fifth-order candidate. They do not decide
its fifth differential or the three-target gate L-D05.

## Complete native coordinates

The full dotted-first weight is `(6,6;4,4,4)`. There are exactly **59169**
ordered trace monomials in **234** trace-signature blocks. The producer's
enumeration is checked against a separately written integer generating
function, with one-use factors for odd traces and geometric factors for
even traces. Every coordinate is checked for its full weight, canonical
ordering and forbidden repeated odd factors.

The six independent generating-function coefficients give

```
59169 - 52094 - 52094 + 41942 + 38606 - 35318 = 211.
```

`verify_flavour_frame.py` imports no producer enumeration, character,
raising or elimination module. It checks every rational kernel vector
against the literal scalar raising equations and checks the unit matrix
on its free coordinates. The original and rebased frames pass **110238**
and **112384** rational equations, respectively. Their **211** independent
vectors saturate the complete character bound. Thus the listed coefficient
functionals are injective on the entire scalar invariant space; all 59169
ordinary coefficients remain exactly reconstructible.

The independent simultaneous dotted/scalar review gives

```
27101 - 23905 - 23905 + 19117 + 17483 - 15832 = 59;
211 - 59 = 152.
```

`verify_joint_frame.py` checks **138681** exact raising equations, all
**152** free-coordinate identity rows, and the complete block partition.
Its modular dotted rank is 59; the independently constructed rational
kernel and the character bound make this an exact rational rank statement.
`SOURCE_COVARIANCE.md` separately proves that the entire native source image
has the required determinant characters. The finite-relation table still
uses the full 211-coordinate scalar frame, including every balanced dotted
component.

## Complete finite-relation image

The path straightening proof gives a 56-row presentation of the ordered
finite-relation image. The independent original trace-log implementation
reproduces every one of its **56 × 211 = 11816** integer entries, with
**zero** mismatches and unchanged source hashes.

`verify_relation_image.py` then uses separate rational elimination. The
three selected rows are 1, 9 and 18, with determinant
**−1692057600000**. All 11816 complete row-span residuals vanish. All
**53 × 211 = 11183** homogeneous residuals also vanish. Consequently the
exact ordered relation rank is **3**, and all **53** homogeneous relation
parameters are retained.

In the original row numbering, the complete identity is

```
row 54 = (-5/4) row 1 + (1/2) row 9 + (3/2) row 18.
```

The complete frame and native covariance extend this checked identity to
all 59169 ordered coefficients. This ordered rank does not assert a rank
for the previously catalogued raw 195-to-81 finite-relation complex.

## Review boundaries

The native source contraction is a separate calculation and has its own
packet and review. A selected coefficient, a dimension count, or the
relation rank above cannot replace that calculation. A complete first-image
membership check would still leave later corrections, all homogeneous
freedom, the final page, and the other two named orthogonal targets to be
resolved. No additional score is assigned by this review.

The root reviewer authored and executed the scalar-frame checks; a
same-model delegated reviewer independently authored and executed the joint
frame and rational relation checks, and executed the separate literal
trace-log replay. Exact source and input digests, timing and coverage are
retained in the corresponding JSON receipts. These are independent
implementations inside one research workflow, not external peer review.
