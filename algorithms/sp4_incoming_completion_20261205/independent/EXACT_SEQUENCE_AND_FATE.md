# Independent incoming-channel and parent-fate logic

Date: 2026-12-05, Asia/Shanghai.

This note uses the preceding published review's notation `C` for the complete
universal trace complex, `I` for its exact Sp(4) identity subcomplex, and `C/I`
for the finite-colour quotient. Subscripts are ordinary letter lengths.
Every space has flavour-first weight `(8,3,3;0,0)`. The source is the only
possible positive-order incoming channel of the published Sp(4) parent.
This is a proof of the inference rules; numerical premises require their
separate complete native certificates.

## 1. What follows from the complete length-eleven identity action

The inherited complete universal ranks and character dimensions are

```text
dim C11 = 9521,
rank(Q0 : C10 -> C11) = 3767,
rank(Q0 : C11 -> C12) = 5754,
3767 + 5754 = 9521,

dim I10 = 16,
dim I11 = 132,
dim I12 = 311,
dim (C/I)11 = 9389.
```

Thus every universal length-eleven cycle is a boundary. Consequently

```text
dim(im(Q0 : C10 -> C11) intersect I11)
    = dim ker(Q0 : I11 -> I12)
    = 132 - rank(Q0 : I11 -> I12).
```

The finite incoming rank is therefore exactly

```text
3767 - (132 - rank(Q0 : I11 -> I12)).
```

In particular, an exact identity rank115 gives finite incoming rank3750;
an exact identity rank116 gives finite incoming rank3751. Neither statement
alone fixes the finite outgoing rank or the source cohomology.

## 2. Why the augmented functionals provide a valid upper bound

The recorded augmented map consists of integer linear functionals of the
complete `Q0` image together with universal Cartan evaluations. The latter
are evaluated at rank six on the universal trace expression; they are not
Sp(4) evaluations of the zero identity. Their common kernel contains every
identity boundary `Q0(I11)`.

More strongly, it contains

```text
im(Q0 : C11 -> C12) intersect I12.
```

Indeed a universal boundary is killed by `Q0` by nilpotence, and by Cartan
restriction because the restricted classical differential is zero. The
finite outgoing rank and finite cohomology dimension are exactly

```text
rank finite outgoing
    = 5754 - dim(im(Q0 : C11 -> C12) intersect I12),

dim H11(C/I)
    = dim(im(Q0 : C11 -> C12) intersect I12)
      - rank(Q0 : I11 -> I12).
```

A certified order195 augmented minor implies

```text
dim(im(Q0 : C11 -> C12) intersect I12) <= 311 - 195 = 116.
```

It follows, without any assumption on universal length-twelve cohomology,
that the following implications are valid:

| Complete identity image rank | Augmented rank lower bound | Finite incoming rank | Conclusion |
|---:|---:|---:|---|
| 116 | 195 | 3751 | finite outgoing5638; finite H11=0 |
| 115 | 196 | 3750 | finite outgoing5639; finite H11=0 |
| 115 | 195 | 3750 | finite outgoing is5638 or5639; finite H11 is1 or0 |

The last row cannot be upgraded to a nonzero class from rank deficiency
alone. A nonzero source needs an explicit identity in the universal outgoing
image that is independent modulo `Q0(I11)`, or another complete argument
identifying that intersection. A universal Cartan-null cycle need not be
declared a universal boundary without proof.

Equivalently, the exact sequence is

```text
0 = H11(C) -> H11(C/I) -> H12(I) -> H12(C).
```

The relevant object is the kernel of the last map. It is not automatically
all of `H12(I)`.

## 3. What would settle the specified parent's quantum fate

The parent has native weight `(7,2,2;1,1)` and length11. For an incoming
page of order `r`, the dotted degrees of its source are `(1-r,1-r)`.
Thus all incoming pages of order at least two are absent. At order one
the complete source is precisely `(8,3,3;0,0)` at length11.

If that complete source cohomology is zero, every incoming page to the
parent is excluded. Combined with the separately certified outgoing
closed completion through order two, this proves nonzero generic formal
survival of the parent under the already stated full-kernel and
Cartan-image hypotheses. It is not a physical nonperturbative theorem.

If the complete source instead has dimension one, its native `Q1` action
must still be computed in the full target quotient. A nonzero pairing
with the parent's returned omega detector proves a nonzero incoming
image, but does not alone prove that the particular parent is a boundary.
The prior discovery packet explicitly does not census the full parent
weight space. An image may have other cohomology components.

To claim that this specific parent is killed, one must therefore establish
an exact target relation

```text
Q1(source) - coefficient * parent = Q0(primitive),
coefficient != 0,
```

in the complete finite-colour target, with the actual representatives
and conventions matched. Alternatively one can prove the complete target
subspace relevant to this image is one-dimensional. To claim survival in
the nonzero-source case, one must prove the parent's class is not in the
entire incoming image. Scalar detector pairings cannot replace these
full quotient statements.

No new score is implied by these conditional inference rules. They keep
the native source decision, the exact parent class, and physical claims
separate at the same fixed normalization.
