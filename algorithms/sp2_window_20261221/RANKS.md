# The level-30 pair and the classical ranks

[Tables and replay](README.md) · [Ordered calculation](first.txt) · [Product calculation](PRODUCTS.md) · [Physical charge](PHYSICAL.md)

Use the [relative divided letters](../frontier_20261220/SU3.md). Write $t$ for the transposed Taylor diagram with row lengths $A=1,B=2,\ldots$ and subscript $Y$ for the number of letters. Its minimum level is twice its size plus the number of boxes below the third row. Let $C_Y$ denote the full multiplicity space, $D_Y$ the classical splitting $Q_0$ out of it and $H^Y$ its cohomology. The isomorphism $\mathfrak{sp}_4\cong\mathfrak{so}_5$ identifies all classical cochains, including the split, products and translations. Both rings of invariant polynomials have basic degrees two and four. [The change of traces](PRODUCTS.md#the-two-regular-lattices) is invertible and triangular in these degrees.

## Rational ranks

Use the [finite Chevalley paths](../g2_d2_20261219/FRAMES.md) and [filtered elimination](../su_windows_20261220/PROOF.md#filtered-elimination). The new [streamed frames](frames.patch) write the same prefix maps in panels. At either prime, a rank minor invertible in the residue field lifts to a unit in the local ring. Subtract both incident minor ranks from the cochain dimension. If this bound is attained both ranks are exact, and solving on the unit minors lifts kernel vectors and annihilators. A zero bound already gives equality. In increasing letter number, the preceding equality fixes the incoming rank. A product or translate of previous cycles independent modulo this image therefore gives a rational lower bound. [pages.py](pages.py) checks the recorded route, parent column, strip, length and stable status at every step.

| Type | Cochains | Incoming | Outgoing | Cohomology | Stable | Proper |
|---|---:|---:|---:|---:|---:|---:|
| $CBBB_7$ | 98 | 67 | 30 | 1 | 0 | 0 |
| $CCCAA_8$ | 1032 | 609 | 420 | 3 | 2 | 2 |
| $CBBBB_8$ | 691 | 435 | 254 | 2 | 1 | 1 |
| $EEE_{10}$ | 2877 | 1144 | 1729 | 4 | 3 | 3 |
| $DDDB_{10}$ | 12915 | 7453 | 5457 | 5 | 5 | 5 |
| $ECCBA_{10}$ | 78941 | 46013 | 32875 | 53 | 52 | 53 |

* Through six the generated columns exhaust the bounds. At $CBBB_7$ the length-six space in cohomology has three generated classes and length eight has zero bound. This fixes both incident ranks at seven. At $CCCAA_8,CBBBB_8$ both neighbours have zero bound.
* At the latter two bottoms the respective free ranks are seven and three. Five and two independent relations follow by multiplying and translating earlier diagonal kernels in [the plane calculation](plane.txt). For the classical bound use only classical relations. At the earlier inputs used here the diagonal and generated ranks attain the entire cohomology. Thus the generated ranks are at most $7-5=2$ and $3-2=1$. The saved columns attain them.
* At seven and eight work modulo the stable image. The above three nonrow bottoms have zero lowering there by degree. The [contraction and reinsertion calculation](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) injects each admitted vertical strip of translations. Apply it to the whole lowest space at once. The two copies at $CCCBB_8$ remain independent. In every diagram the number of these strips plus the generated rank is exactly the upper bound. No proper factors at eight can contain the seven-letter class.
* At nine every class is a quadratic product of a length-seven class or its translate. Stable traces have even length. At ten the full bound at $ECCBA$ is reached with one additional product from $CCCBA_8$ and a quadratic. At $EEE$ the neighbouring bounds vanish. The [first map](#the-first-differential) proves that at most three of the four classes are stable. A proper product there cannot contain a new length-eight class since each of their diagrams has more than three rows. There is no length-three class.
* Every other bound is attained by stable columns. The stable upper bound at $ECCBA_{10}$ uses 240 free inputs, 186 independent [constant relations](PRODUCTS.md#constant-relations) and two independent first coefficients from the length-seven bottom and its products into $DBBBBA_9$. Here no first image enters $ECCBA_{10}$, since the only possible first source outside closed products is $EEE_{10}$. Thus the classical stable rank is at most $240-186-2=52$. This argument uses the already established total dimension 53 and the two lower-length targets. The 52 recorded columns give the opposite inequality.

For the proper quotient subtract the unit and one primitive on each hook of the quadratic and quartic from the stable part. Indeed the scalar restrictions to two planes distinguish the quadratic square and quartic. Their translated hooks are detected by [Taylor lowering](../su_windows_20261220/PROOF.md#taylor-lowering) modulo decomposables. Higher polarized scalar rows reduce to the two basic invariants by polarization and the Leibniz rule. The additional proper columns are precisely the length-nine space and the indicated product at ten. Apply the [dotted-derivative intersection formula](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) before expanding to [native blocks](data/sp2-31.csv.gz).

## The first differential

The [registered input](SINGLET.md) is the full flavour determinant to power five. [first.py](first.py) uses the [ordered single, pair and triple rules](../su3_d1_20261221/COMPONENTS.md) including both orders, every spectator and all graded signs. For type $C_2$ the Casimir at Dynkin labels $(x,y)$ in the same common units is
$$
C_2(x,y)/\lambda=(x+y)(x+y+4)+y(y+2),\qquad C_2(2,0)/\lambda=12.
$$
Here $\lambda$ is the common metric factor in the ordered calculation. In the pair matrix $K$ of that calculation replace the single and double adjoint subtractions by 12 and 24. The defining matrix-unit bases independently give the following multiplicities on the symmetric and alternating squares of the adjoint.

| Eigenvalue | $-24$ | $-16$ | $-12$ | $-4$ | $0$ | $8$ |
|---|---:|---:|---:|---:|---:|---:|
| Symmetric | 1 | 5 | 0 | 14 | 0 | 35 |
| Alternating | 0 | 0 | 10 | 0 | 35 | 0 |

[The dense calculation](first.cpp) constructs the kernel on successive sets of signatures. At the source the split ranks from lengths eight through eleven are $402,1144,1729,1339$. In particular $1546-402-1144=3068-1729-1339=0$.

| Allowed nonsingle packets | Columns | Closed | Modulo all boundaries |
|---|---:|---:|---:|
| Five pairs | 1028 | 221 | 1 |
| Also three pairs and a triple | 2565 | 916 | 4 |
| Also one pair and two triples | 2877 | 1148 | 4 |

The first two signatures give the entire quotient. A restriction to single and pair letters loses three classes. The full left kernel at the destination has $12915-7453=5462$ rows. Apply it to the ordered images of all four independent classes. At zero-based row 132, column 2, the entries after the common factors are 115 modulo 251 and 111 modulo 239. The saved complement at 251 gives 42 at the same row. The augmented incoming rank is 7454. Each of the four active packet channels on that complement separately fails closure. The defects span three directions and their signed sum is zero. The [replay](first.txt) also tests the anticommutator on noncycles at nine and ten.

The source and destination ranks are exact by the preceding induction. These nonzero entries give a rational lower bound of one. Three independent classes are products of closed generators and have zero first image. Therefore
$$
\operatorname{rank}\big(d_1:EEE_{10}\longrightarrow DDDB_{10}\big)=1 .
$$

## Later differentials

In the [Taylor selection rule](../n4_d2_20261219/WARD.md) at order $r>0$ subtract $r$ from each of the first three rows and insert $r$ two-box rows immediately below them. The length becomes $Y+1-r$. [Every destination](pages.txt) from $CBBB_7,CBBBB_8,CCCAA_8$ is empty. Closed lifts give closed translations and marked products. Their leading terms span the remaining columns except for the fourth at $EEE_{10}$. Its possible second and third destinations $CCCBB_9,BBBBBB_8$ have dimensions two and one, but the first differential has already removed the source. Passing to its kernel modulo its full image leaves no further pair. The one bottom component and six components at the next level give
$$
16\,103\,640-2(1+6)=16\,103\,626.
$$
