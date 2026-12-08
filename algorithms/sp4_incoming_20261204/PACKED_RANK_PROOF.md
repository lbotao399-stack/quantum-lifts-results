# Exact meaning of the packed identity-image rank calculation

This calculation uses the unchanged undifferentiated native letters, the
native weight `(0,0,8,3,3)` in dotted-first order, and the ordinary lengths
eleven and twelve. It proves rank lower bounds only. A modular zero is never
used to conclude that a rational polynomial is zero.

## 1. The coordinate encoding is an exact relabelling

The seven byte values represent these native flavour subsets, in the
original tuple order:

| Byte | Native subset | Native parity |
|---:|---|---:|
| 0 | `(0,)` | 0 |
| 1 | `(0,1)` | 1 |
| 2 | `(0,1,2)` | 0 |
| 3 | `(0,2)` | 1 |
| 4 | `(1,)` | 0 |
| 5 | `(1,2)` | 1 |
| 6 | `(2,)` | 0 |

Both dotted degrees remain zero. No letter, derivative direction allowed
by this charge, trace factor, coefficient or normalization is discarded.
Lexicographic order of byte words agrees with the original tuple order.

For a trace containing `f` odd letters, reversal has exactly the native
sign `(-1)^(length + f*(f-1)/2)`. Moving a prefix containing `r` odd letters
to its cyclic end has sign `(-1)^(r*(f-r))`. These are the same signs and
the same canonical representative as `canonical_literal`. Opposite signs
on the same cyclic word force its coefficient to vanish. Sorting trace
factors counts inversions of the odd trace factors, and an identical
repeated odd trace vanishes. The packed canonicalizer implements precisely
these rules; the order-preserving encoding introduces no additional sign.

## 2. Every proposed source is an exact rational finite-colour identity

The unprojected recipe is the literal polarized symplectic Pfaffian identity
on ten marked half-edges in an eight-dimensional defining representation.
It uses all signed perfect matchings, all complementary path contractions,
and the original Koszul permutation sign. The marked Pfaffian is zero in
rank four as a tensor identity over characteristic zero. The packed code
uses the original `contractions(4,length,pattern)` list and applies precisely
the same trace canonicalization and fermionic inversions. Thus its source
is an exact identity before any finite-field computation.

Flavour raising and lowering act on each exterior subset by replacement
of one index with the original exterior insertion sign. They are even
derivations and preserve the ideal of finite-colour polynomial identities.
The rational highest projection is the existing ordered compact extremal
projector from `general_highest_projector.py`:

```text
root (1,2), shift 2;
root (0,2), shift 3;
root (0,1), shift 2.
```

For each root its summand of order `k` is the original `k` successive
raisings followed by `k` lowerings, multiplied by

```text
(-1)^k / [k! * product over r=0,...,k-1 of (weight_difference + shift + r)].
```

This is the same rational operator, in the same convex root order, as the
native construction. The corresponding highest-weight identity follows
from the native `sl(3)` flavour relations and that compact extremal-projector
identity; the extra zero-raising assertions modulo the prime are executable
controls, not a replacement characteristic-zero proof. Dotted raising
vanishes identically in the declared zero-dotted charge sector.

### Independent finite characteristic-zero proof of highest output

`verify_packed_projector.py` supplies a separate exhaustive proof at this
fixed flavour weight; it imports no native or packed algebra. Every native
letter is an exterior power of the defining three-dimensional flavour
representation. The total flavour degree is fourteen. Tensor products,
graded symmetrizations, trace identities and highest spaces therefore occur
as subquotients of the fourteenth tensor power of that defining
representation. Over the rationals this is a direct sum of polynomial
irreducible representations labelled by partitions of fourteen with at
most three rows.

Only the sixteen partitions dominating `(8,3,3)` can contain that weight.
For each partition, the independent verifier uses the explicit model

```text
Sym^(first_row-second_row)(V)
  tensor Sym^(second_row-third_row)(V*)
  tensor det(V)^(second_row).
```

This model contains the required irreducible representation: the product
of the first coordinate to the first symmetric-power degree and the last
dual coordinate to the second symmetric-power degree is its highest
vector, with exactly the displayed partition as weight. The model may
contain additional irreducibles, which do not invalidate the check.

On monomials the independent flavour action is the elementary differential
operator `x_i d/dx_j - y_j d/dy_i`; the determinant factor contributes only
to the diagonal weights. The verifier enumerates the entire `(8,3,3)`
weight space of every model and applies the exact rational ordered
projector. Both simple raising actions vanish on every output, using
`Fraction` arithmetic. There are exactly fifty basis monomials across the
sixteen complete model weight spaces.

Consequently the two raising-after-projector identities hold on every
possible irreducible constituent of the native degree-fourteen flavour
space, including arbitrary multiplicities and its trace-identity
subquotients. This establishes characteristic-zero highest output
independently of finite-field controls or a symbolic assertion about the
projector formula. It makes no claim about the new identity-image ranks.

Every intermediate root projector preserves the weight `(8,3,3)`.
The raised lower-flavour occupation is three in each of the three roots.
Consequently its fourth successive raising is identically zero. Only
orders `k=1,2,3` can contribute. The positive successive divisors are

```text
root (1,2): 2, 6, 12;
root (0,2): 8, 18, 30;
root (0,1): 7, 16, 27.
```

All are invertible modulo `1000003`. The packed recurrence therefore
computes the reduction of this explicitly defined rational polynomial.
If a raised row vanishes modulo the prime earlier than its rational
counterpart, every subsequent raising of its reduction also vanishes.
Stopping at that point changes no finite-field coefficient of the
rational operator.

The packed implementation omits the final primitive integer normalization.
That choice does not modify the rational subspace or the differential:
it simply retains the unnormalized rational projector output, whose
coefficients have the above prime-invertible denominators. It never infers
rank from a zero modular representative. The old-control comparison finds
and checks the nonzero scalar relating each retained primitive polynomial
to this unnormalized reduction.

## 3. The full differential is retained

For each letter the code enumerates every split of its nonempty flavour
subset into two nonempty ordered subsets. The empty native constant is
excluded exactly as in `q_word_literal`. The sign exponent contains:

```text
parity of every preceding letter in the full trace product;
size of the original flavour subset;
(size of the first subset + 1) * size of the second subset;
the inversion count between the two ordered subsets.
```

The resulting two letters replace the original at the same ordered trace
position, after which the complete native canonicalization is applied.
These are all terms of the literal Taylor differential. The computation
does not separate or discard any fermion-degree component of an image.
All canonical-word coefficients are accumulated in one image dictionary.

The rational differential preserves the finite-colour ideal and commutes
with the even flavour action. Therefore every calculated image belongs to
the corresponding full highest-weight identity space. Its exact
nilpotence is inherited from the original generating-letter differential
and the graded derivation rule. The old-control comparisons additionally
check the entire image and its squared differential in the packed
implementation.

## 4. Signed feature sums give rigorous lower bounds

The feature function assigns every canonical native output word a bucket
and a sign using the fixed, explicitly encoded word and domain-separated
SHA256 digest. Each of the 384 output entries is the sum of the signed
coefficients of every word assigned to that bucket. This defines 384 fixed
integer linear functionals on the complete native word space.

No probabilistic assumption about SHA256 and no injectivity assertion is
used. A collision can reduce the measured rank. It cannot raise the rank
of the underlying polynomial images, because applying a linear map cannot
increase rank.

Suppose the recorded square minor of these functionals on the selected
images has nonzero determinant modulo `1000003`. Every selected source has
the specified rational Pfaffian/projector definition, with denominators
invertible at that prime. The recorded matrix is its genuine reduction.
If the rational images were dependent, clearing their prime-invertible
denominators would force every same-order minor to vanish over the
rationals and hence modulo the prime. The nonzero recorded determinant
contradicts this. Its order is therefore a valid characteristic-zero lower
bound for the full identity differential.

This argument applies to the entire image of each source together. It does
not add ranks from separate projections of one image and does not infer
the rational nullity from a finite-field kernel.

## 5. Relation to the complete incoming-source decision

The complete identity dimension at length twelve is 311. If the two
registered full-image calculations reach orders 116 and 195, exact
nilpotence and the complete character dimension give

```text
116 + 195 = 311,
dim H12(identity complex) = 0.
```

Together with the established complete universal result
`9521 - 3767 - 5754 = 0`, the exact quotient-complex argument gives

```text
finite incoming rank = 3767 - 16 = 3751,
finite outgoing rank = 5754 - 116 = 5638,
finite source cohomology = 9389 - 3751 - 5638 = 0.
```

See the independent review
`research-roadmap/unified/reviews/2026-12-04-sp4-incoming-identity-criterion.md`
for the proof and its absence of any universal length-twelve cohomology
assumption. Before both rank witnesses exist, this remains only a
conditional criterion. Neither outcome decides the parent's outgoing
quantum differential or its complete survival.
