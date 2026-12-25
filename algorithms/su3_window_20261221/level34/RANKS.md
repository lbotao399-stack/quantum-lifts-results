# Signed ranks and products at level 34

In the [transposed Taylor basis](../RANKS.md) a diagram $t$ of size $d$ has minimum level $2d+|t_{>3}|$. Here A through Z in a diagram name encode successive row lengths 1 through 26. For example EEDB is $(5,5,4,2)$. Use the native split $Q_0\Psi=[\Psi,\Psi]/2$ with the constant ghost removed.

## Boundary minors

At fixed length and sign use the [finite traceless colour construction](../../frontier_20261220/SU3.md#rational-ranks). At the scalar top $3d\le51$, so the [commuting quotient proof](../../su_windows_20261220/PROOF.md#terminal-scalar-quotient) applies also at both primes. The cochain dimension test includes every branch of the signed hook character. The [previous solver](../flow.cpp) handles the first 72 diagrams in order of increasing largest signed cochain dimension, with diagram name breaking ties. The remaining 20 use [bounds.cpp](bounds.cpp) with the same row elimination and a different evaluation of the split.

Here is the change of basis used by [endpoints.cpp](endpoints.cpp). A packet specifies a nondecreasing sequence of sizes of the nonsingleton letters. Separate its maximal leading run of equal letters. At the end of this run fix both the intermediate Taylor diagram and colour representation. The exchanges within the run leave this endpoint and the path to its right fixed. Thus the signed average over the run is the direct sum over endpoints of the run projector tensored with the identity on the remaining path space. Use the same recursive equal-letter projection as [the full construction](../../frontier_20261220/tail.cpp) for a run ending at each fixed endpoint. In a run of length $r$, after projecting the last $r-1$ entries, this is the compression of
$$
\frac{1+(r-1)(-1)^{k+1}(12)}{r}
$$
for size $k$ and exchange of the first two entries $(12)$. Indeed the cosets moving the first position to any other position become equal after compression apart from the signed exchange. When bounding the distance of a colour node from the singlet, the remaining letters beyond an open endpoint are allowed up to their remaining **degree**. The fixed endpoint is tested exactly. This bound can only add intermediate paths that end with zero multiplicity.

Write $E,D$ for inclusion and projection of the run image, $DE=1$. In the coordinate order with the suffix varying fastest, the full inclusion and projection on that summand are $E\otimes1$ and $D\otimes1$, followed or preceded by the stored reordering. Removing a leading pair reads strided lines of $E\otimes1$. To move a later letter, expand the leading letter, move the selected letter through the rest, apply the adjacent Taylor and colour exchanges, then compress the result. Reverse the sequence and exchange orientations for the projection. This gives the two recursions used in [split.cpp](split.cpp). Applying them to a matrix of coefficients or first to the identity gives the same linear map. The split coefficient, crossing signs, equal-letter multiplicity and singleton prefix are retained. The controls compare both recursions to expanded paths and reapply the propagated kernels on all rows.

Each sampled matrix gives a lower bound by the [pivot-row argument](../RANKS.md#two-finite-fields-and-the-rational-upper-bounds). The rows pivoted by the preceding differential can be eliminated from the current domain using actual boundaries. For a lower bound it also suffices to restrict to any subset of domain columns. The 3098 new signed length entries have the two finite-field checks in [the receipt](receipt.txt).

## Rational saturation

A rank gain over a computed lower bound reduces the cohomology upper bound at **both** adjacent lengths of that sign. Thus it suffices to reach one endpoint of each edge by an independent cohomology lower bound. [census.py](census.py) tests this condition edge by edge before any augmented rank is used.

Begin with the [commuting columns](data/su3-34-cartan.jsonl.gz) at ordinary sign $(-1)^Y$. All boundaries restrict to zero. Three earlier stable lines have no Cartan cochain. Their one-box predecessors have zero cohomology at the indicated length.

| Line | $Y$ | Predecessors | New vertical strips |
|---|---:|---|---|
| DDD | 9 | DDC | EEDAA |
| EEE | 10 | EED | FFE |
| FEE | 11 | EEE, FED | FFE, GEE |

By [Taylor lowering](../../su_windows_20261220/PROOF.md#taylor-lowering) their translates on each permitted vertical strip are independent and still have zero restriction. The following earlier classes generate one copy each **modulo stable classes**. Every one-box predecessor has zero quotient at the same length. The same anticommutator proof therefore applies in this quotient.

| Line | $Y$ | $C$ | New vertical strips |
|---|---:|---:|---|
| BBBBB | 7 | $-1$ | CCBBBAA |
| DCCBB | 9 | $-1$ | DDCBB, ECCBB |
| GDD | 10 | $-1$ | GEE, HED |
| EDDB | 10 | $-1$ | EEDB, FDDB |

In particular, on EEDB and GEE an invisible ordinary class and an opposite class can cancel in the signed Euler sum. At $C=-1$ the length-ten translations already give the full bounds
$$
57410-24331-33078=1,\qquad 5487-1407-4079=1 .
$$
This fixes the adjacent ranks. The length-eleven dimensions are consequently
$$
60065-33078-26970=17,\qquad 10194-4079-6113=2 .
$$
The complete list of new opposite signs is

| Diagram | $Y$ | $C$ | Cochains minus incident ranks |
|---|---:|---:|---:|
| EEDB | 10 | $-1$ | $57410-24331-33078=1$ |
| GEE | 10 | $-1$ | $5487-1407-4079=1$ |
| FDDB | 10 | $-1$ | $71971-29169-42801=1$ |
| FDDB | 11 | $+1$ | $79804-42508-37295=1$ |
| HED | 10 | $-1$ | $5697-1206-4490=1$ |
| HED | 11 | $+1$ | $13331-4513-8816=2$ |
| IDD | 11 | $+1$ | $4304-1250-3053=1$ |
| IDD | 12 | $-1$ | $7335-2988-4346=1$ |

## The two images

Use the [connected hooks and product rule](../../frontier_20261220/SU3.md#stable-image-and-proper-products). At level 34 a stable class is proper except for the basic hooks of lengths two and three. At length seven all proper factors have length at most five and are stable. The additional class at CCBBBAA is therefore outside proper products. At DDCBB and ECCBB the length-nine extra is a translate of the [proper product at DCCBB](../../frontier_20261220/SU3.md#the-additional-product-at-43322). Translation preserves that image. Up to length eleven the factors have length at most nine, so their signs multiply to the ordinary sign. This excludes all opposite classes there from products.

At DBBBBAA and CCBBBB the possible final operations on a stable class of length nine are one translation, multiplication by a quadratic, or multiplication by a cubic. All preceding operations lie on strict subdiagrams. [maps.cpp](maps.cpp) computes the matrices there. [relations.py](relations.py) verifies every possible horizontal strip, checks the earlier stable dimensions against the Cartan frames and leaves the last operation formal. The difference $d-Y$ cannot decrease, so only differences through seven are needed. The earlier Cartan coordinate minors are units at 251. Hence the preceding matrices lift as actual stable maps.

Apply the [graded commutator identities](../../frontier_20261220/SU3.md#the-additional-product-at-43322) with labels 1, 2, 3 for the three operations in the stated order. In particular, the bracket of two successive odd operations in 1122 gives a plus. The resulting multiplication operator commutes with a second quadratic multiplication. The ranks after accumulating columns of relations are

| Diagram | Last-operation space | 11 | 22 | 23 | 12 | 13 | 122 | 123 | 1122 | Dimension bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| DBBBBAA | 80 | 1 | 7 | 16 | 20 | 22 | 41 | 52 | 53 | $80-53=27$ |
| CCBBBB | 23 | 1 | 3 | 5 | 8 | 8 | 14 | 17 | 17 | $23-17=6$ |

Both bounds equal the Cartan ranks. To decide the other products, [parents.py](parents.py) reads the [old signed witness columns](../../frontier_20261220/data/su3-32.json.gz). [supplement.cpp](supplement.cpp) reconstructs 332 earlier frames from the scalar tops, the indicated operations and the saved complements. It verifies closure in the original 251 basis. The old top and complement columns lift by the unit pivot equations at their already exact ranks. Their products and translations lift by functoriality.

Append the closed columns to the incoming differential. Start the shared kernel with the identity on the appended columns. At each cut include the corresponding packet times the current coefficient matrix. Multiply the coefficients by the restriction of the new shared kernel to the old coordinates and extend by zero on purely local kernels. This is ordinary block elimination with the appended columns present from the first step. All five tests have $C=-1$.

| Diagram | $Y$ | Stable columns tried | Additional quadratic parent | Incoming rank | Augmented lower bound | Gain |
|---|---:|---:|---|---:|---:|---:|
| DBBBBAA | 9 | 80 | BBBBBAA, $Y=7$ | 15754 | 15782 | 28 |
| CCBBBB | 9 | 23 | CBBBBA, $Y=7$ | 6756 | 6763 | 7 |
| IDD | 12 | 0 | GDD, $Y=10$ | 2988 | 2989 | 1 |
| EEDB | 11 | 259 | none | 33078 | 33095 | 17 |
| FDDAA | 11 | 660 | none | 58560 | 58623 | 63 |

The incoming ranks were proved exact first. Every gain reaches the full signed cohomology dimension. In the first two rows one direction is therefore proper beyond the stable image. The IDD row proves the only opposite-sign product. In the last two rows all directions are stable, including one kernel direction beyond Cartan ranks 16 and 62.

The [weight audit](census.py) uses the [dotted intersections](../../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) for cohomology and both images. It checks all cochain dimensions independently against the ordinary and twisted Weyl calculations, verifies the consecutive ranks and expands each zero and nonzero ordered charge block.
