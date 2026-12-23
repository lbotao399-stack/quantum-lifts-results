# Quadratic and cubic annihilators of the first image at 36

[The product test at 50](../SEARCH48.md#a-possible-role-of-first-division) · [First image](../../su3_d1_20261221/README.md) · [Straightening](../quadratic/SECOND.md) · [Calculation](annihilator.py) · [Ranks](annihilator.txt)

Use the [ordered relative complex and protected inputs](../../su_quantum_20261221/SATURATION.md#the-two-complexes) of $SU(3)$. Write $x$ for a classical cycle on the negative, eleven-letter FFF line outside stable products. Its nonzero first image $v=d_1[x]$ belongs to the stable space at EEEB. Use [transposed Taylor rows](../../su_windows_20261220/PROOF.md), with $A=1,B=2,\ldots$.

**For every polarized quadratic or cubic scalar trace $q$, the classical product $xq$ has a closed lift through order two.** This also holds after any further products with classes closed through that order and any translations of the resulting class. The assertion includes classes that are zero already classically. It makes no claim about survival of an incoming map.

## All scalar components

At eleven letters the EEEB stable space has dimension 11 and its diagonal restriction has rank 9 at 251. The [Cartan image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) puts $v$ in the kernel of restriction over the rationals. The scalar trace of degree two or three adds a horizontal strip in the transposed convention. The next row can have at most two boxes since there are two dotted directions. Interlacing with $(5,5,5,2)$ therefore leaves exactly the following possibilities. The number of letters is $Y$.

| Degree | Output | $Y$ | Last operations | Independent relations | Upper bound | Diagonal minor |
|---:|---|---:|---:|---:|---:|---:|
| 2 | GEEB | 13 | 1,116 | 1,087 | 29 | 29 |
| 2 | FEEBA | 13 | 2,634 | 2,567 | 67 | 67 |
| 2 | EEEBB | 13 | 1,067 | 1,046 | 21 | 21 |
| 3 | HEEB | 14 | 1,783 | 1,744 | 39 | 39 |
| 3 | FEEBB | 14 | 3,149 | 3,103 | 46 | 46 |
| 3 | GEEBA | 14 | 5,106 | 5,003 | 103 | 103 |

For example the four nonempty rows already force the second and third new lengths to be five and the fourth to be two. The new fifth row has length zero, one or two. All remaining boxes go in the first row.

The [last-operation reduction](../quadratic/README.md#stable-images-with-zero-diagonal) starts from the [census through 36](../../su3_window_20261221/level36/data/su3-36.json.gz). Relations are propagated by multiplication, translation and the classical graded identities. At each step a relation minor at 251 lifts over the rationals with denominator prime to 251. The upper bound obtained this way equals a diagonal minor in **every** output. Hence restriction is injective on each rational stable output and these relations suffice. In particular the multiplication by $q$ kills the whole kernel, regardless of the choice of $v$. As a separate check, at 251 the two independent kernel columns have zero image in all six presentations.

## The residue of the relation

Let $\hbar$ be the formal loop parameter and $Q=Q_0+\hbar Q_1+\hbar^2Q_2+\cdots$ the ordered supercharge. Use the [straightened pair](../quadratic/SECOND.md#straightening-the-level-36-pair) with $X$ starting at $x$ and $\widehat v$ a closed universal lift evaluated in three colours. Then
$$
QX=\hbar\widehat v+O(\hbar^3).
$$
To use the classical product zero we need exactness of $\widehat v q$ modulo $\hbar^2$.

Every parent used in the table has at most five rows, by containment. For a relation from the census, start at its compact top of level at most 36. Subtract the full boundary of a primitive at order zero from a homogeneous universal lift. Its first residue has length $Y-1$ and sign $(-1)^Y$. This excludes stable products at that length, including the [only hit](../../su3_window_20261221/level36/PARTNERS.md) through 36. The residue is closed on the first page. Any nonzero class would survive and give an independent first division. The [only such division](../../su_quantum_20261221/README.md#the-two-changes-at-level-36) starts at the six-row CCCBBB top. It cannot occur in these parents.

As in the [four-row proof](../quadratic/SECOND.md#relations-through-first-order), two universal lifts agreeing classically differ after a boundary by a universal cycle of the wrong sign at length $Y-1$. This cycle is exact. Thus the vanishing extends from compact tops to all polarized components by the chain symmetries. It propagates through products and translations. Above the census the only additional identities used are universal ones, for which the same lift independence applies. Equality of the two bounds in each row then gives a finite primitive $K$ such that
$$
\widehat v q=QK+O(\hbar^2).
$$
Here products of lifted representatives use the marked operation. Multiplication on the right by the closed scalar intertwines $Q$. Therefore
$$
Q(Xq-\hbar K)=\hbar(\widehat v q-QK)+O(\hbar^3)=O(\hbar^3).
$$
Changing the first correction by a classical cycle changes the second residual by its first image, which vanishes in the induced quotient.

## Consequence at level 50

Take a product of $x$ and scalar traces of degrees two and three, allowing translations on the scalar factors. If the total number of translations on those factors is smaller than the number of factors, at least one scalar remains untranslated in every term of the classical Leibniz expansion. Pair it with $x$ first and apply the preceding construction. This argument uses Leibniz on the leading product only. The later multiplications use their full marked lifts.

In the proposed GFFBB channel the factor has four letters and Taylor degree five. Tracelessness excludes a one-letter trace and polarized Cayley–Hamilton reduces the degree-four scalar to products of quadratics. The CB and BBA components thus use two quadratic factors and only one translation. The product starting from $x$ cannot supply a nonzero second differential by this route. This leaves other sources at GFFBB open.

## Reproduction

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) from this directory.

~~~sh
python3 -Bu compressed.py
python3 -Bu annihilator.py 2 --native --compare
python3 -Bu annihilator.py 3 --native --compare
~~~

Omit `--native` to use the original FLINT reduction. With `--compare` the small contracted relation arrays are also checked against the full tableau formula.

The [native elimination](compressed.cpp) uses the [same field operations](field.hpp) as the signed complex. It stores the previous projection in bytes. For each matrix of relation columns, factor its transpose. The kernel is the identity on the free coordinates. Copy those rows of the previous projection and add the kernel coefficients on the pivot coordinates times the corresponding pivot rows. Check the kernel against the original matrix, the identity on the retained coordinates and the factorization of the diagonal map. Only after these tests are the reduced maps used at the next diagram.

The two reductions agreed on 39 intermediate records for the quadratic and 82 for the cubic. The following measurements count user plus system CPU seconds for relation elimination with the Cartan operators already generated. Peak resident sizes are in bytes. They describe the measured runs on one Mac.

| Degree | Original seconds | Native seconds | Original peak | Native peak |
|---:|---:|---:|---:|---:|
| 2 | 153.87 | 31.24 | 1,193,607,168 | 700,170,240 |
| 3 | 1,772.96 | 245.67 | 2,430,255,104 | 1,220,902,912 |
