# Complete third- and fourth-page inputs for the seventh F4 power

The [completed second-page calculation](../f4_seventh_extension_20261212/README.md)
leaves the next two incoming maps on the seventh glueball unresolved. This
packet computes their complete native cochain inventories and proves a
reduction of their correction equations. It retains every spin/flavour
singlet Taylor type and every homogeneous correction. No symmetry-selection
operator is applied to a cochain. **The score stays 76; no differential rank
is inferred from these dimensions.**

[Registration](REGISTRATION.json) was written before these calculations.
The unchanged character inputs are pinned in each output. The independent
[alternating-polynomial check](../physical_products_20261212/f4-branching-review.json)
agrees on every branching coefficient, using no symmetric-group character
routine from the producer.

## All adjacent spaces

All charges use the repository's dotted-first convention. Length counts
every native letter. The three columns are respectively the classical
boundary domain, source, and classical target. These are cochain dimensions,
not cohomology dimensions.

| Incoming order | Complete charge | Lengths | All adjacent dimensions |
|---|---|---|---|
| 3 | (4,4;3,3,3) | 15,16,17 | 21346195, 5584247, 658486 |
| 4 | (3,3;4,4,4) | 16,17,18 | 62411166, 16449134, 1946077 |

Each order contains exactly ten spin/flavour singlet Taylor types, each
with branching multiplicity one. The full tables follow.

### Third order

| Taylor type | Length 15 | Length 16 | Length 17 |
|---|---:|---:|---:|
| (6,6,3,1,1) | 1754221 | 442569 | 50798 |
| (6,5,3,2,1) | 5322160 | 1394771 | 163456 |
| (6,4,3,3,1) | 3328685 | 898501 | 108556 |
| (7,6,3,1) | 1682142 | 395968 | 42191 |
| (5,5,3,2,2) | 2038607 | 569050 | 71253 |
| (5,4,3,3,2) | 2141214 | 614650 | 78259 |
| (7,5,3,2) | 2967479 | 726526 | 80352 |
| (4,4,3,3,3) | 333841 | 101602 | 14062 |
| (7,4,3,3) | 1533716 | 385228 | 43595 |
| (7,7,3) | 244130 | 55382 | 5964 |
| **Total** | **21346195** | **5584247** | **658486** |

### Fourth order

| Taylor type | Length 16 | Length 17 | Length 18 |
|---|---:|---:|---:|
| (5,5,3,3,1,1) | 9481801 | 2510208 | 298787 |
| (5,4,3,3,2,1) | 14371360 | 3960331 | 484199 |
| (5,3,3,3,3,1) | 2992684 | 852200 | 108034 |
| (6,5,3,3,1) | 13626700 | 3363926 | 372597 |
| (4,4,3,3,2,2) | 3299071 | 969917 | 127363 |
| (4,3,3,3,3,2) | 1154738 | 349252 | 46491 |
| (6,4,3,3,2) | 12023234 | 3088597 | 354883 |
| (3,3,3,3,3,3) | 88602 | 29305 | 4707 |
| (6,3,3,3,3) | 2069149 | 546285 | 64687 |
| (6,6,3,3) | 3303827 | 779113 | 84329 |
| **Total** | **62411166** | **16449134** | **1946077** |

The existing full Taylor Ward criterion singles out `(4,4,3,3,3)` and
`(3,3,3,3,3,3)` as the types whose shifted highest weights equal the
seventh-power target. Their respective source dimensions are 101602 and
29305. The complete tables retain all other types as well; these selected
dimensions are not substituted for the full native domains.

## Every correction has one second jet

Use the correction notation of the preceding Ward calculation. For an
incoming order `r` and its `k`th correction, with `0 <= k < r`, the exact
charges and native length are

\[
 (7-r+k,7-r+k;r-k,r-k,r-k),\qquad Y=13+r-k.
\]

The total Taylor degree is `14+r-k`. Its excess over the length is one.
Because the relative complex contains no degree-zero letter, each word
therefore has exactly one second jet and all its other jets have degree
one. The complete alternatives for that second jet are a matter fermion,
a differentiated scalar, and a second ghost jet. For `s=r-k` their numbers
of first scalars and first ghosts are respectively

| Second jet | First scalars | First ghosts |
|---|---:|---:|
| Matter fermion | 3s-2 | 14-2s |
| Differentiated scalar | 3s-1 | 13-2s |
| Second ghost jet | 3s | 12-2s |

The two dotted species and three flavour slots are distributed according
to the exact charges. No separate vanishing assumption is imposed on the
three alternatives: mixed classical cycles remain allowed.

In the unchanged native kernels, `Q_j` has `j+1` inputs and lowers the
three flavour degrees by `j` each. A nonzero term requires `3j` flavour
slots among its inputs. On every correction above, those inputs contain
at most `j+2` flavour slots. Consequently

\[
 3j-(j+2)=2j-2>0\quad(j\ge2),
 \qquad Q_jX_k=0\quad(j\ge2).
\]

This is a literal termwise support exclusion, before a cohomology quotient
or a choice of any homogeneous correction. It concerns the bare kernels
on these complete correction domains. It does not make the induced higher
differentials vanish.

## The complete remaining equations

At third order the source and its two corrections obey

\[
 Q_0X_0=0,\qquad Q_0X_1=-Q_1X_0,\qquad
 Q_0X_2=-Q_1X_1,\qquad d_3[X_0]=[Q_1X_2].
\]

At fourth order the complete additional equation and output are

\[
 Q_0X_3=-Q_1X_2,\qquad d_4[X_0]=[Q_1X_3].
\]

Each equation must be solved on its whole native space, and every
classical kernel at each step must remain free. The inventory of these spaces
is

| Incoming order | Correction index | Charge | Length | Full cochain dimension |
|---|---:|---|---:|---:|
| 3 | 0 | (4,4;3,3,3) | 16 | 5584247 |
| 3 | 1 | (5,5;2,2,2) | 15 | 663400 |
| 3 | 2 | (6,6;1,1,1) | 14 | 23895 |
| 4 | 0 | (3,3;4,4,4) | 17 | 16449134 |
| 4 | 1 | (4,4;3,3,3) | 16 | 5584247 |
| 4 | 2 | (5,5;2,2,2) | 15 | 663400 |
| 4 | 3 | (6,6;1,1,1) | 14 | 23895 |

The last kernel has dimension `23895-2959=20936`, as previously proved.
The preceding, order-two slot has classical rank `79099` and kernel
dimension `663400-79099=584301`; its 79101-dimensional terminal space has
two classical cokernel directions. Those are genuine compatibility
conditions for the next chain equation. Surviving the second differential
at the target does not automatically supply every third-order correction.
No kernel dimension for the two newly inventoried source maps is asserted. A future
nonzero answer must survive every earlier boundary and induced image in
both endpoints. A proof that the third map vanishes would also have to
cover the full third-page source before a fourth-page target can be used.

There is a useful dual formulation with the unchanged functionals of the
second-page proof: `lambda Q1 = eta Q0` and `eta Q1 = widehat h Q0`.
On an admissible third-order correction chain the target pairing reduces
exactly to

\[
 \lambda Q_1X_2
 =\eta Q_0X_2
 =-\eta Q_1X_1
 =-\widehat h Q_0X_1
 =\widehat h Q_1X_0.
\]

On an admissible fourth-order chain it is `widehat h Q1 X1`. Thus the next
calculation is the full extension of `widehat h Q1` through the next
classical map, or an exact obstruction to that extension. The previous
kernel has five columns. Fixing its three independent scalar-bracket
values leaves the complete two-dimensional homogeneous dual freedom.
Both remaining directions must stay available. An arbitrary choice of
one kernel column is not a lift decision.

Their difference annihilates `Q0`. On a source admitting the first
correction its contribution is therefore `Delta h Q1 X0 = -Delta h Q0 X1 = 0`.
Failure to extend one arbitrarily fixed dual functional on every classical
cycle would still not prove a positive third differential: the two
compatibility conditions selecting admissible first corrections must be
included.

More precisely, the full next classical matrix has dimensions
`658486 by 5584247`. Compose the two homogeneous dual directions with
`Q1` and adjoin both resulting compatibility rows. Their composed rank
has not been calculated and is not assumed to be two. The zero test is
membership of `widehat h Q1` in this augmented row space, or equivalently
a full dual extension after retaining both homogeneous changes of
`widehat h`. Its terminal covector has nine scalars, four first ghost jets
of each dotted type, and must satisfy every matter, differentiated-scalar
and pure-ghost equation. The existing six-scalar extension does not
contain this map. Parity permits the channel and supplies no vanishing
shortcut; see the [independent routing proof](../physical_products_20261212/F4_REVIEW.md).

Under the same full Taylor covariance used in the earlier packet, orders
three and four are the only remaining incoming orders for this target.
The required source highest shape is `(7-r,7-r,3,...,3)`, with `r` rows
of length three after the first two rows. For `r=5,6,7` this is not a
partition: its first two rows would be shorter than a later row. No
polynomial Taylor representation has that highest weight. For `r>=8`
the incoming dotted degrees themselves are negative. This is an exact
representation-compatibility exclusion; all actual cochain spaces in the
two remaining orders are still retained above.

## Reproduction and verification limits

From the repository root:

```sh
python -B algorithms/f4_higher_inventory_20261212/verify.py
```

For fresh timed inventories, supply nonexistent output paths to `run.py`
with `--order 3` and `--order 4`. The original runs used one affinity core.
Their integer CPU times were 969378316 and 1662750851 nanoseconds; their
recorded resident-memory peaks were 34908 and 41612 KiB. These are input
construction costs, not full lift-solver timings.

The review regenerates all sixty cochain counts with the inherited Weyl
engine, independently checks all twenty branching multiplicities by
Jacobi--Trudi and an alternating polynomial, and authenticates the prior
239-by-5 integral kernel while proving its rational rank is five. It
rechecks all seven correction slots. The native Lie-colour character
algorithm is inherited; this packet does not call its replay a second
independent implementation. The earlier full marked-map Gram identities
remain the explicitly cited existing evidence. The new rank decisions
and the positive fourth-differential gate remain open.
