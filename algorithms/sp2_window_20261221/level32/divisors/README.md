# The two leading kernels first intersect at level 32

[Regular lattices through 29](../../PRODUCTS.md#the-two-regular-lattices) · [Common Laurent relations](../PRODUCTS.md) · [Translation and first images](../RANKS.md#the-translated-first-image) · [Projection output](receipt.txt)

Compare $SO(5)$ and $Sp(2)=USp(4)$ by matching their named defining traces. Use the regular state space modulo $\hbar$-torsion, for the native loop parameter $\hbar$. Take the saturated marked image on each side, the intersection of the regular state space with the Laurent span of marked products. At each level the common rational trace recipes modulo the [common relations](../PRODUCTS.md#the-last-two-relations) give a free regular input lattice $L$. Its rank through level 32 is $25\,472\,083$.

Write $U_{SO},U_{Sp}$ for the kernels on $L/\hbar L$ after reducing the two maps to their respective saturated images modulo $\hbar$. They describe the directions requiring one division. All nonunit input factors are simple. The two kernels have dimension $35\,673$ each. Their intersection has dimension **36**, all at level 32.

## Where disjointness fails

Use transposed Taylor diagrams with row sizes $A=1,B=2,\ldots$ and the subscript indicating length. A leading relation on one side restricts to zero on diagonal jets. This remains true for a first state image by [Cartan vanishing](../../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The two defining recipes have identical evaluations on their signed eigenvalue lists. Thus the rank of $U_{Sp}$ in the orthogonal reduction is at most the smaller of its dimension and the orthogonal leading rank minus the diagonal rank.

There are 69 input types with 152 simple directions before expansion in weights. An initial full-disjointness test at 251 failed. At the two exceptional types the diagonal already accounts for the entire leading rank. The two computations with the resulting upper bound give

| Type | Free inputs | Leading | Diagonal | Simple | Rank of $U_{Sp}$ in the other reduction |
|---|---:|---:|---:|---:|---:|
| $FFD_{12}$ | 100 | 1 | 1 | 1 | 0 |
| $HDD_{12}$ | 173 | 2 | 2 | 2 | 0 |
| Other 67 types combined | | | | 149 | 149 |

Here both exceptional diagrams have size sixteen. Only the scalar weight level $2\cdot16=32$ occurs in the truncation. The ordinary three-flavour dimensions for $(6,6,4)$ and $(8,4,4)$ give
$$
\dim(U_{SO}\cap U_{Sp})
=1\cdot\frac{1\cdot4\cdot3}{2}
+2\cdot\frac{5\cdot6\cdot1}{2}=36 .
$$

## Lower bound on the other 149 directions

At $DCC_8$ use the [two independent harmonic evaluations](../../PRODUCTS.md#the-two-regular-lattices). A recipe on four quadratics and one on the harmonic quartic times two quadratics each have nonzero class in the same one-dimensional space. Multiply the second recipe by the rational factor that makes the two equal on the symplectic side. Under the Lie isomorphism the two recipes acquire opposite factors $16,-16$ on the orthogonal side. Their difference is a symplectic leading relation whose orthogonal image spans $DCC_8$.

Apply identical translations and quadratic multiplications on both sides. The leading symplectic difference stays zero, while the orthogonal result is a nonzero common scalar times the indicated descendant whenever that descendant survives. Each extra quadratic supplies the same factor two. Thus it suffices to bound the descendant rank in one copy of the Lie algebra, starting from **any** nonzero vector in $DCC_8$.

[The calculation](columns.cpp) starts from the full $104-103=1$ quotient. At each subsequent diagram project the translated and multiplied columns against the complete classical incoming space. At two places one must also remove a first state image. Compute this image from the entire four-dimensional $EEE_{10}$ kernel quotient, then use the proved [translated equality of the lines](../RANKS.md#the-translated-first-image). The independent ranks at 251 and 239 are

| Type | Classical incoming | First image | Additional descendants |
|---|---:|---:|---:|
| $DDDB_{10}$ | 7,453 | 1 | 2 |
| $EDDB_{10}$ | 34,231 | 1 | 7 |

Every test column is checked closed. Each dual vector used in the rank test is verified against the original split on every incoming column. The deterministic free entries of the dual vectors only select a minor. A lower rank would leave the test inconclusive. The [classical ranks](../RANKS.md) and the first image ranks are exact and lift on unit minors. The successive projected nonzero minors therefore give rational lower bounds on the descendant spaces. The calculation retains pivots before the additional quartic tests. All lower bounds are attained with translations and quadratic products alone. The extra quartic columns are unnecessary for this assertion. In particular the two zero ranks follow from the diagonal argument, independently of the tested columns.

## Relative elementary divisors

In the common Laurent space each saturated lattice pulls back to $L+\hbar^{-1}\widetilde U$, where $\widetilde U$ lifts its reduction kernel. Lift a basis of the intersection, complete it separately in each kernel and extend the union to the reduction of $L$. Each intersection vector contributes a unit since the factor $\hbar^{-1}$ occurs in both lattices. On the remaining $35\,673-36=35\,637$ vectors of either kernel exactly one side requires division. Thus the identical-label map has the following relative orders.

| Level | $\hbar^{-1}$ | $1$ | $\hbar$ | Common divisions |
|---|---:|---:|---:|---:|
| Through 29 | 6,186 | 6,347,480 | 6,186 | 0 |
| 30 | 4,941 | 3,769,139 | 4,941 | 0 |
| 31 | 9,012 | 5,943,960 | 9,012 | 0 |
| 32 | 15,498 | 9,340,230 | 15,498 | 36 |
| Through 32 | 35,637 | 25,400,809 | 35,637 | 36 |

The determinant order is zero. The negative powers obstruct a regular identification by identical defining recipes. This calculation is on the marked image. The [Lie isomorphism](../../../centralizer_20261222/VACUA.md#the-first-two-zero-blocks) changes the defining recipes, and neither calculation fixes the physical dictionary at inverse couplings.

## Replay

From this directory with Python 3.10 or later, run

~~~sh
python3 -BS review.py
python3 -Bu run32.py
~~~

[The short check](review.py) reads both projections and the [order table](../data/orders.csv). It uses the Jacobi–Trudi determinant with complete characters generated by $(1+uz^3)^2/(1-uz^2)^3$, where $u$ records the Taylor degree and $z$ the level. This is independent of the [strip expansion](count.py). [The full run](run32.py) uses the [level-32 build](../rebuild.py) with the Chevalley frames, C++17 and Accelerate or OpenBLAS. The two prime calculations share the ordered first kernel and Taylor recouplings. See [hashes and all 138 projection rows](receipt.txt).
