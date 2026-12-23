# A new nine-letter singlet at level 42

[Search](../DOTTED_TARGETS.md) · [Signed calculation](rectangles.py) · [Zero weights](zero_weight.py) · [Evaluation](diagonal_cycle.cpp) · [Record](rectangles.txt)

In the [ordered relative complex](../../n4_d2_20261219/WARD.md) of undeformed $SU(3)$ take the compact top with dotted counts first, three flavour degrees last, letter count $Y$ and charge conjugation $C$.
$$
(5,5;2,2,2),\qquad Y=9,\qquad C=-1,\qquad
j=2\cdot16+10=42,\qquad 2J_L=16-9=7.
$$

There is **one new classical generator**. It is a singlet of flavour and dotted rotations. Its restriction to commuting jets is nonzero, and it survives every perturbative differential under the [formal hypotheses](../../su_quantum_20261221/SATURATION.md#the-two-complexes). Whether it belongs to the saturated image of the protected products requires a further test of divided relations.

## Signed ranks and last operations

Use the [transposed Taylor rows](../../su_windows_20261220/PROOF.md), with $A=1,B=2,\ldots$. The sign is negative throughout. The two ranks are the incoming and outgoing classical splits $Q_0$. The [path-frame calculation](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) uses all finite identities. The same differences result at primes 239 and 251, with the full rows at 239.

| Rows | $Y$ | Cochains | Incoming | Outgoing | Difference |
|---|---:|---:|---:|---:|---:|
| BBBBB | 7 | 68 | 42 | 25 | 1 |
| BBBBBAAA | 7 | 2,743 | 1,280 | 1,462 | 1 |
| BBBBBBAAA | 9 | 11,982 | 7,438 | 4,543 | 1 |
| BBBBBBB | 7 | 1,882 | 749 | 1,133 | 0 |
| BBBBBBBA | 9 | 7,502 | 4,589 | 2,913 | 0 |
| BBBBBBBB | 9 | 10,070 | 5,635 | 4,434 | 1 |
| BBBBBBBBB | 11 | 26,982 | 18,612 | 8,369 | 1 |

Each rank is initially a lower bound by a unit minor. The neighbouring differences in the same sign at $Y-1,Y+1$ vanish. Nilpotence therefore fixes the two ranks over the rationals. In each one-dimensional quotient, omit the rows at the independent incoming pivots, set the single free coordinate of the outgoing kernel to one, and solve the pivot equations. The omitted equations hold by the rank equalities. This also gives rational lifts of the modular representatives, with unit denominators at the chosen prime.

At BBBBBBBB the only one-box parent is BBBBBBBA. The only horizontal two-strip parent is BBBBBBB. Neither contributes at the required length. A horizontal three-strip is impossible. These tests are exhaustive. By the [census through 36](../../su3_window_20261221/level36/README.md) the first class outside protected products occurs at 24. Since $24+24>42$, every proper product has a stable factor. Use polarized Cayley–Hamilton to reduce scalar traces to degrees two and three. Move translations off that factor by the classical Leibniz rule. This leaves a last translation or a last scalar multiplication, precisely the [operations just tested](../primaries/PROOF.md#upper-bound-of-one-at-gff).

## A direct detector on the Cartan

For each signed colour path evaluate every adjoint factor on the Cartan. A colour path starts and ends at the trivial Lie algebra weight. As every inserted adjoint weight is zero, only the zero-weight space of each intermediate representation contributes.

[The edge construction](zero_weight.py) uses the [Chevalley bases](../../su_windows_20261220/colour.py). Start with the highest-vector inclusion into the preceding representation tensored with the adjoint. Descend to each required weight by acting with the lowering generator on each of the two output factors and adding. Select the lowering words defining the input basis. Combine conjugate paths by the same signed eigenspace as the [split tables](../../frontier_20261220/tables.py). Up to nine letters there are 70 required single edges. For each applicable two-step matrix in the actual table, contract both possible diagonal coordinates on both slots. Exchange must give the reversed pair and the bracket must vanish. All 472 tests pass at each prime.

[The evaluator](diagonal_cycle.cpp) contracts the single-slot prefix in one tableau branch, independent of colour. It expands successive tail letters through their equal-letter embeddings. The weights of the resulting linear combination depend on the Taylor branches and the letter positions alone. It is therefore a functional of the Cartan restriction. For the three tests the pseudorandom coefficients are fixed by the seeds 601, 602 and 603. A nonzero value in any test suffices. The transpose of the complete incoming split is applied separately to every functional.

| Rows | Incoming columns checked per test | Pairings modulo 239 | Pairings modulo 251 |
|---|---:|---|---|
| BBBBB | 73 | $7,-70,17$ | $109,99,-77$ |
| BBBBBAAA | 1,881 | $51,38,-110$ | $-1,-81,-74$ |
| BBBBBBBB | 9,989 | $88,48,2$ | $-12,14,125$ |

The kernel representatives and functionals in the two fields may differ. The unit-minor lifts and the contractions above give a nonzero rational restriction in each case. By the [Cartan image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) the image of every perturbative differential restricts to zero. Thus no incoming differential reaches the singlet. The [compact shift rule](../../su3_window_20261221/level36/PARTNERS.md#all-incident-pairs) bounds the outgoing order by the third row minus two, here zero.

## Independent check of the incoming first map

At nine letters the incoming first differential has source CCCBBBB. Compute the following negative multiplicities. The last column is the dimension of the image of the classical protected products on the Cartan over the field with 251 elements.

| Shape | Cochains | Incoming | Outgoing | Cohomology | Protected diagonal |
|---|---:|---:|---:|---:|---:|
| CCCBBBB | 268,920 | 115,080 | 153,756 | 84 | 81 |
| CCCBBBA | 192,949 | 91,303 | 101,552 | 94 | 90 |
| CCBBBBB | 85,246 | 42,051 | 43,167 | 28 | 27 |
| CCCBBB | 37,300 | 19,447 | 17,825 | 28 | 27 |
| CCBBBBA | 60,349 | 32,898 | 27,423 | 28 | 26 |
| CCBBBB | 11,278 | 6,756 | 4,515 | 7 | 6 |

At fixed length nine every diagram involved is a nonrow, since the width is at most three. Use the [exterior-strip decomposition](../../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction) under Taylor translations and lowerings on each of the last two columns. The Cartan product image is preserved because restriction intertwines both operations. The [lowering scalar](ADJOINT.md#positive-sign) on each proper strip is a unit at 251. The 572 strips in the downward closure have scalars between 7 and 102. The splitting by iterated lowering thus also works in this field. The degree is at most 17 so all required permutation projectors are regular.

Each lowest copy, killed by every lowering, contributes once for each vertical strip. Invert this count by subtracting horizontal strips of odd size and adding those of even size. This is the identity between the generating series of exterior powers and the inverse of the alternating series of symmetric powers. For the two columns respectively the dimensions at CCCBBBB after removing translations are
$$
84-94-28+28+28-7=11,\qquad
81-90-27+27+26-6=11.
$$
The lowering projection to the lowest summand commutes with restriction. In particular a lowest vector of the diagonal product image lifts to a lowest product by applying this projection to any product preimage. The first count therefore leaves no further lowest class. Over the rationals the first count is unchanged by the adjacent rank equalities, and the eleven product columns lift by the same strip projectors and a unit minor. This argument needs no rational upper bound on the diagonal image.

Products of protected inputs are closed to first order. By the [translation identities](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels), first images of translations are translations. The destination has no such column since its only one-box parent vanishes. Thus all 84 first images vanish independently of the direct detector.

## Two products

Multiply the indicated normalized cycles by the quadratic scalar and project the horizontal strip using [the product code](words.cpp). Augment the incoming split with one product column. The two fields give the same ranks.

| Parent | Destination | Ordinary rank | Augmented rank | Output rows |
|---|---|---:|---:|---:|
| BBBBBAAA at 7 | BBBBBBAAA at 9 | 7,438 | 7,439 | 11,982 |
| BBBBBBBB at 9 | BBBBBBBBB at 11 | 18,612 | 18,613 | 26,982 |

After removing the preceding pivots the augmented nullities are
$$
14\,667+1-7\,229-7\,439=0,\qquad
44\,968+1-26\,356-18\,613=0 .
$$
The product columns are closed and their images are independent of the boundaries. At 39 the nine-letter singlet is a proper product. At 48 the eleven-letter singlet is a proper product of the new generator. These ranks concern classical multiplication.

## Replay

Run with the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) and assertions enabled.

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/transfer/rectangles.py
~~~

Pass `--work PATH` with an unused directory to inspect the generated representatives, pivot files, signed tables and individual logs. The [record](rectangles.txt) gives both sets of ranks, detector values and file digests.
