# One marked isomorphism through level 30

[Prior test](TEST.md) · [Cochains](TENSOR.md) · [Projection and independent checks](REVIEW.md) · [Reproduction](receipt.txt)

In the [ordered relative theory](../n4_d2_20261219/WARD.md) of undeformed four-dimensional $\mathcal N=4$ super Yang–Mills, remove state torsion and extend coefficients to the Laurent field $\mathbb Q((\hbar))$ in the loop parameter. The identification of defining traces and translated hooks for $SO(7)$ and $Sp(3)=USp(6)$ extends to a charge-preserving algebra isomorphism through $j=2(E+J_L)=30$. Here $E$ is the energy and $J_L$ the left spin component.

The new test is multiplication of a three-dimensional complement at 26 by the six quadratic scalars. **All 18 products are independent at each end, and all 18 are marked over the Laurent field.** The two nonzero tensors below agree after one change of the input lifts. Regular orders at the two ends differ. The result concerns two formal weak-coupling algebras. It does not prove physical S-duality.

## The marked subalgebra

The [classical ranks](../so7_window_20261221/level30/RANKS.md), [simple divisions and common kernel](../so7_window_20261221/level30/RING.md) and [symplectic analysis](../sp3_window_20261221/level30/RING.md) give the following calculation, cumulative through 30.

| Quantity | $SO(7)$ | $Sp(3)$ | Different charge positions |
|---|---:|---:|---:|
| Classical dimension | 20,642,218 | 20,623,082 | 1,668 |
| Surviving dimension | 20,623,082 | 20,623,082 | 0 |
| Leading marked dimension after state pairings | 20,620,824 | 20,616,249 | 841 |
| New directions after one division | 1,388 | 5,963 | |
| Laurent marked dimension | 20,622,212 | 20,622,212 | 0 |
| Outside the marked span | 870 | 870 | 0 |

There are 51,784 [physical charge positions](../so7_window_20261221/level30/data/physical.csv.gz). The first state map removes $2\cdot9\,568$ components on the orthogonal side. At each full Taylor type and letter count the **same expressions** give $26\,258\,690-20\,622\,212=5\,636\,478$ constant relations in total. Independence of the leading and divided reductions excludes further Laurent relations. Quotienting the free marked algebra by this common kernel identifies its two images as algebras. The 870 count components including descendants.

## Coordinates for the 18 products

Use the [two input lifts](TENSOR.md) $X_B,X_C$, with $B$ denoting $SO(7)$ and $C$ denoting $Sp(3)$. The subscript on a Taylor shape counts letters, and $A=1,B=2,\ldots$ in the row codes. The input types $DCCB_{10}$ and $CBBBB_9$ differ by the determinant and dotted-pair shift. At the lowest compact weight each has three flavour components. Write $L$ for the six polarizations of the defining quadratic trace.

The product of one fundamental with a symmetric pair decomposes into the symmetric cube (FCCB, dimension ten) and its complement (EDCB, dimension eight). On tensors symmetric in slots two and three the projector to the cube is the average of the identity and the swaps $(12),(13)$. Apply its complement to get the other eight components. Use the horizontal-strip embedding of [the plane calculation](exact/probe.hpp) in each summand. It can equivalently be fixed by requiring that multiplication of the first low basis expression by $L$ has coefficient two in the first output coordinate below. The weight of the first input is $(1,1;4,3,3)$ on the orthogonal side and $(2,2;3,2,2)$ on the symplectic side, with the two dotted degrees first. The [recoupling coefficients](TENSOR.md#symplectic-input-and-output) convert the symplectic column to the same compact frame.

[The basis file](exact/results/recipes.json) gives the 67 lists of successive expressions. A key is a diagram and a letter count. `power` of even degree means half the defining trace, since one plane has eigenvalues $x,-x$. Otherwise a record selects a parent and its zero-based column, then appends a simultaneous translation or multiplies by the indicated plane power, projecting on the specified output shape. This is a coordinate description in the defining traces. It leaves their normalization fixed.

Write $A_i$ for the 13 columns of `DCCB-10`. In their common Laurent quotient the six independent columns have indices
$$
0,\ 1,\ 2,\ 4,\ 5,\ 8.
$$
In each output take as first six coordinates the images of these six expressions by multiplication with $L/2$. Append the two combinations in [EDCB.last](exact/results/EDCB.last) or [FCCB.last](exact/results/FCCB.last) of the 69 or 77 universal columns. These last combinations have zero diagonal evaluation. [The projection proof](REVIEW.md#no-loss-on-the-required-quotient) verifies independence modulo the full constant kernel. Complete the output basis with the first independent remaining marked columns modulo that kernel, and then any complement to the marked image in the full survivor space. All additional coordinates are **zero**. This includes all quotient coordinates.

In each of the two channels the following eight coordinates multiply the indicated compact tensor projector. They are the coefficients of $LX_B$ and $\hbar LX_C$, respectively.

| Coordinate | $LX_B$ | $\hbar LX_C$ |
|---|---:|---:|
| 1 | $-2048/105$ | 0 |
| 2 | 0 | 0 |
| 3 | 0 | 0 |
| 4 | $-2048/21$ | 0 |
| 5 | $4096/21$ | 0 |
| 6 | $-65536/945$ | 0 |
| 7 | $131072/4725$ | $-11773411328/13365$ |
| 8 | $16384/1575$ | $-1471676416/4455$ |

[EDCB.quot](exact/results/EDCB.quot) and [FCCB.quot](exact/results/FCCB.quot) store these two columns followed by the 13 products of $A_i$ with $L/2$. The first line of a matrix gives rows and columns, then each nonzero entry is given by row, column and exact value from index zero. Each of the two irreducible channels has a nonzero column. Their distinct compact types give ranks $8+10=18$. In the quotient by the marked subalgebra both maps have rank zero.

## Why these coefficients determine the products

A regular lift is a class in regular cohomology modulo state torsion. Use the [polynomial Cartan restriction](../so_sp_product_map_20261221/LOCALIZATION.md#a-global-restriction-and-its-support) on classes. This map commutes with the two [Taylor currents](../so7_sp3_window_20261221/MOMENTS.md). Indeed they are derivations on cohomology by the [marked-edge identity](../so_sp_product_map_20261221/SHEAR.md#the-marked-edge), which allows either operand to be any closed class. On marked generators their actions agree with the ordinary Taylor substitutions. After inverting the scalar discriminant the marked expressions generate, and the derivation of an inverse is fixed. Multiplication by the diagonal discriminant is injective, giving equivariance before localization.

At the source $DCCB_{10}$ the entire space of polynomial Cartan tensors has dimension six and the marked span attains six. Subtract the unique marked class in this type with the given restriction from the orthogonal input at leading order. At $CBBBB_9$ the restriction is zero by oddness under simultaneous sign reversal of the three planes. We claim that each resulting input has a unique homogeneous regular lift of zero Cartan restriction, equivariant for the currents. Restore the subtracted marked expression afterwards to specify $X_B$.

For a coefficient of positive order $r$ the total Taylor degree and length both drop by $r$. Starting from $(12,10)$ or $(11,9)$ the lower spaces have degree at most eleven or ten and length two less than degree. Every possible diagram of degree $d\le11$ with fourth row at most two has least level at most $2d+\max(0,d-3)\le30$ for $d\ge3$. Smaller degrees with this excess have no states. [The lower-space check](exact/scope.py) verifies in all 191 orthogonal and 135 symplectic diagrams that the final space is entirely marked at leading order and injects on the Cartan. The comparison uses the first images on the orthogonal side. It does not require the marked expressions to exhaust all polynomial Cartan tensors at these lower types.

Choose homogeneous linear lifts of the final-page classes. Suppose their Cartan coefficients through order $r-1$ vanish. The first failure to intertwine a current through that order would restrict to zero and have a leading value in an injective lower space. Hence the lifts intertwine through that order. At order $r$ the discrepancy contributes to the Cartan restriction only through the lower marked image, by the same lower-space calculation. Modulo that image the Cartan coefficient is consequently equivariant. The [product shift rule](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) requires third row at least $2+r$. It excludes every $r>0$ at CBBBB and every $r\ge2$ at DCCB. At DCCB the only remaining order gives odd length nine and zero polynomial restriction. Thus the coefficient lies in the lower marked image. Subtract its marked lift at that order. This proves existence by induction. The first difference of two such lifts would have zero restriction in an injective lower space, proving uniqueness and equivariance. Although an individual projection to a compact weight need not commute with a shear, the argument uses whole Taylor modules before taking compact weights.

Now compare the multiplication maps with the marked expressions found by [the cochain computation](TENSOR.md). The difference is equivariant. The two orthogonal leading products agree with the marked candidates by construction, and the first differences vanish in the complete first quotient. Any remaining first discrepancy of order $r\ge2$ must start in a horizontal two-strip extension of DCCB. By interlacing its third row is at most three. No such shift is possible. On the symplectic side the once-divided marked candidates are regular. The first nonzero reduction is identified with the corresponding shifted type by the determinant and dotted pair. This is the same Taylor module after the Berezinian twist, the one-dimensional character accounting for the two gained dots and three lost flavours. Thus the divided candidate gives an equivariant map on the shifted input. The leading products agree, and every horizontal extension of CBBBB has third row at most two. This excludes even an order-one discrepancy. These tests exclude corrections inside earlier images as well.

## One map and its inverse

In the last two coordinates both columns point along $(8,3)$. Their scalar ratio is
$$
\frac{16384/4725}{-1471676416/13365}=-\frac{99}{3143840}.
$$
On both channels simultaneously the matrix of lift changes has rank six. Adjoining the two products gives rank seven. [The same solution](exact/results/solution) works for all 18 columns. In the low basis let
$$
S=-\frac{1024}{105}A_0-\frac{1024}{21}A_4
  +\frac{2048}{21}A_5-\frac{32768}{945}A_8 .
$$
The halves in $S$ account for the $L/2$ in the output basis. The two maps fix every marked expression and act on the first complementary copy by
$$
X_B \longmapsto -\frac{99}{3143840}\hbar X_C+S,\qquad
X_C \longmapsto -\frac{3143840}{99\hbar}(X_B-S).
$$
Substitution cancels $S$ in either composite. Multiplication by **each** of the six $L$ gives the displayed columns with the same $S$. Taking the scalar separately on the two summands would not suffice.

At each of the three charge positions at 26 the survivor dimension is 9,366 and the marked dimension is 9,365. The six-column calculation exhibits a solution in a smaller equivariant space. For arbitrary charge-preserving choices, let the new input at one such position be $a X_B+P$ at the first end and $b X_C+R$ at the other, with nonzero Laurent scalars $a,b$ and arbitrary marked vectors $P,R$ at that charge. If $\lambda=-99\hbar/3143840$, the first is sent to
$$
\frac{a\lambda}{b}(b X_C+R)+a S+P-\frac{a\lambda}{b}R .
$$
The products change by the same marked polynomials multiplied by each of the six traces, with concatenation followed by the common constant relations. This includes all other marked diagrams, in particular $FCC_{10}$, and all three positions independently. The formula transports the solution to any choices of splitting.

Finally the lowest positive level is four, with just these six components. Outside the marked image the next level after 26 is 27. Thus $27+4>30$ and $26+26>30$. Apart from the unit and marked products, the 18 tested entries exhaust all multiplications in this truncation. Pair any bases of the higher complements in the same order at each charge, using the reverse pairing for the inverse. Their dimensions agree by the full charge comparison. This proves the extension through level 30.

## Replay

Use the requirements of the [orthogonal replay](../so7_window_20261221/level30/README.md#reproduce) and GMP with its C++ interface. The checks require assertions. From this directory the first command verifies the exact coordinate reduction using the stored cochain data. The second also reconstructs the independent full calculations in the two fields. The third regenerates those rational cochain inputs from scratch, checks the preimages and compares the uncompressed data byte by byte.

~~~sh
python3 -Bu exact/verify.py
python3 -Bu exact/verify.py --independent
python3 -Bu exact/cochains.py
~~~
