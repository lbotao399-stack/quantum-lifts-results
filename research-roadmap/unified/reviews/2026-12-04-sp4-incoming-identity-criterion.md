# Independent review of the Sp(4) incoming identity criterion

Date: 2026-12-04, Asia/Shanghai.

**The proposed sufficient criterion is correct.** It does not assume
vanishing of universal cohomology at length twelve. This is a conditional
proof audit, not a certificate that the two required identity-image minors
have already been computed.

All spaces in this note have the fixed native charge `(8,3,3;0,0)` and the
repository's unchanged trace and differential conventions. Write the
universal cochain space, its exact finite-colour identity subspace, and the
finite Sp(4) quotient as `C`, `I`, and `C/I`, respectively; subscripts give
the ordinary letter length. The differential increases that length by one.

The established universal middle cohomology is zero because the complete
maps have independent minors of orders 3767 and 5754 and

```text
9521 - 3767 - 5754 = 0.
```

Exact nilpotence makes these lower rank bounds the actual two rational
ranks. The complete finite-character dimensions give

```text
dim I10 = 5039 - 5023 = 16,
dim I11 = 9521 - 9389 = 132,
dim I12 = 9466 - 9155 = 311.
```

Assume that actual rational finite-colour identities, with every required
fermion-degree component in the same vectors, give image-rank lower bounds

```text
rank(Q0 : I11 -> I12) >= 116,
rank(Q0 : I12 -> I13) >= 195.
```

The exact identity ideal is preserved by `Q0`, and `Q0^2=0`. Therefore

```text
rank(Q0 : I11 -> I12) + rank(Q0 : I12 -> I13) <= dim I12 = 311,
116 + 195 = 311.
```

Both ranks must equal the displayed bounds and the identity cohomology at
length twelve vanishes exactly:

```text
dim H12(I) = 311 - 116 - 195 = 0.
```

The short exact sequence of complexes `0 -> I -> C -> C/I -> 0` gives the
following portion of its long exact sequence:

```text
H11(C) -> H11(C/I) -> H12(I) -> H12(C).
```

The first and third terms are zero. Exactness consequently forces
`H11(C/I)=0`, regardless of `H12(C)`. No assumption about the last term is
needed for the injection into `H12(I)` or for its consequence.

## Direct rank derivation without the long exact sequence

The same conclusion follows by counting the intersections removed from
the universal map images. Since the universal length-eleven cohomology is
zero, its closed cochains are exactly its incoming image. Within `I11`
the closed subspace has dimension

```text
132 - 116 = 16.
```

Thus quotienting by `I11` removes exactly sixteen directions from the
universal incoming image. The finite incoming rank is

```text
3767 - 16 = 3751.
```

Every vector in the intersection of the universal outgoing image with
`I12` is closed. The complete closed identity subspace at length twelve
has dimension `311 - 195 = 116`; the image of `I11` already supplies all
116 of these directions. Hence this intersection has exactly dimension
116, without using universal length-twelve cohomology. The finite outgoing
rank is

```text
5754 - 116 = 5638.
```

The complete finite middle calculation is therefore

```text
9389 - 3751 - 5638 = 0.
```

## What must be certified by computation

The image-rank witnesses must be native-coordinate minors of the images of
literal rational Sp(4) identities. A finite-field kernel guessed from
evaluations is not such an identity. A nonzero modular minor of genuine
rational images does provide the required characteristic-zero lower bound.

The second image calculation must retain every length-thirteen output
component together. Summing ranks of separately projected fermion-degree
outputs does not establish rank 195. Conversely, no complete basis of
`I13` is needed merely to certify 195 independent images in the universal
native output coordinates, provided those coordinates are complete and the
underlying identities and differential are exact.

Once these two image witnesses and the stated completeness data are
certified, the only positive incoming page for the Sp(4) parent is absent:
its classical source cohomology is zero. This still does not settle the
parent's outgoing first or second differential, its complete quantum
survival, or a new benchmark gate by itself.
