# Which protected products survive division?

[Comparison](README.md) · [Marked dimensions](data/marked.csv.gz) · [Diagonal ranks](data/cartan.txt) · [Deletion](deletion.txt) · [All possible changes](saturation.txt)

Use the same polarized even defining traces, translated hooks and prescribed marked product on both sides. Take the [ordered-action and short-input assumptions](../su_quantum_20261221/SATURATION.md) and [the two current identities](../so7_sp3_window_20261221/MOMENTS.md). The common input at each weight is the free stable algebra of these hooks. Work in regular cohomology modulo torsion over $\mathbb Q[[\hbar]]$, where $\hbar$ is the native relative loop parameter. Its reduction is the final page by cancellation of the classical and first pairs. A regular product vanishing upon reduction can be divided once there and tested again. The field after allowing negative powers is $\mathbb Q((\hbar))$.

## Four independent planes

Restrict all inputs to four planes. Both groups give the same trace polynomials there. The extra orthogonal direction is zero. A split boundary and an incoming [page image](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) vanish on this test.

The two Weyl groups act by all $2^4\,4!=384$ signed permutations. [weyl.py](weyl.py) constructs their 20 representations from pairs of Young diagrams of total size four, with the entries of the second tableau carrying a minus sign. Adjacent exchanges in one tableau use contents. Between tableaux they exchange the entries. The squared dimensions sum to 384 and the character Gram matrix on signed cycle types is $384$ times the identity.

For tensoring with the four-plane representation, fix the last coordinate. Its inclusion pairs tableaux identical after removing the last box, with the last signs opposite. Move that coordinate to every other one by conjugation. Direct substitution verifies every simple generator. The character test gives multiplicity one for each such inclusion and zero otherwise. Compose two inclusions and exchange the plane slots. [The rational solve](weyl.py) checks the exchange back on every tensor entry. A signed cycle of length $l$ and sign $\epsilon$ contributes $(1-\epsilon z^l)^{-1}$ to the symmetric-power series and contributes $l\epsilon^{k/l}$ to the trace of the $k$th power if $l$ divides $k$, zero otherwise.

[diagonal.cpp](diagonal.cpp) starts at 251 with scalar rows of lengths two through eight, then adds all Taylor translations and products with these scalar rows. At 239 it starts from all scalar plane invariants and reverses the column order. Every such invariant is a combination of products of even power sums by subtraction of collisions of plane assignments, with Newton reduction above eight. Thus both ranks are lower bounds. The two [replays](diagonal.txt) give the same 1,332 rows. On **each** diagram and length the generated rank equals the symplectic classical stable image. The latter is an upper bound since diagonal evaluation factors through that image. This identifies the entire symplectic reduced kernel.

## Four simple zeros

Subtract the [orthogonal first images](FIRST.md) from the orthogonal stable ranks. There are four discrepancies with the diagonal. All have length twelve.

| Input | Stable | Orthogonal reduction | Symplectic reduction | First destination |
|---|---:|---:|---:|---|
| HCC | 95 | 85 | 84 | GBBB |
| ICC | 135 | 126 | 125 | HBBB |
| HDC | 227 | 215 | 214 | GCBB |
| HCCA | 391 | 370 | 369 | GBBBA |

At $HCC$ the [eleven symplectic relations](../sp4_product_20261221/PRODUCT.md) have ten-dimensional kernel under the first remainder. It is exactly the orthogonal kernel. On the extra column the coefficient is $-69120/72=-960$. For the three added boxes the [Taylor commutator](../su_windows_20261220/PROOF.md#taylor-lowering) gives all three images from the lowest one. A translated copy cannot be killed by all lowerings. On a symplectic relation the first remainder is obtained from the first charge of its identity lift, since the stable target at odd length is zero. The [first-order lowering argument](../so7_sp3_window_20261221/SATURATION.md) applies at these ranks with the same commutator. Thus testing all lowerings identifies its kernel with the orthogonal reduced kernel also at each extension.

## The other ten possible changes

At order $r$ the [marked map](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) shifts the first three rows down by $r$, inserts $r$ rows of length two and takes $Y$ to $Y-r$. [saturation.py](saturation.py) tests every reduced relation against both final pages. Apart from the preceding four rows only the following sources can reach anything.

| Order | Inputs of length twelve |
|---|---|
| One | FCCB |
| Two | DDDAA, EDDA, EED, EEDA, EEE, FDD, FDDA, FED, GDD |

On each such input both reduced kernels are the diagonal kernel, the image of $H^{12}(I)$ for the symplectic trace ideal $I$. We show these relations are generated by products and translations of exact Laurent relations. All length-ten relations are exact in this sense by the same shift test.

Quotient $H^{12}(I)$ by products of $H^{10}(I)$ with the quadratic hook and all its translates. In the dual endpoint filtration a positive hook can only be a single quadratic hook. Its deletion detects its entire coefficient, as in [the rank-three argument](../so7_sp3_window_20261221/SATURATION.md#the-decisive-multiplication-at-dccb). The remaining zero-hook coordinates have only one endpoint pair in the listed rows. On these, delete the scalar quadratic circle with its multiplicity and project to the length-ten cohomology. Deletion commutes with the ordinary cut. With the [unit sections](../sp4_window_20261221/RANKS.md), each resulting rank is a rational lower bound. In the table the last column gives independent copies in the quotient from the indicated lowest types, including the type itself when applicable.

| Type | $\dim H^{12}(I)$ | Zero-hook dimension | Deletion rank | Origins |
|---|---:|---:|---:|---|
| DDD | 2 | 2 | 1 | DDD |
| FBBB | 3 | 3 | 2 | FBBB |
| FDB | 4 | 4 | 3 | FDB |
| EDCA | 5 | 3 | 2 | EDCA |
| FCBB | 8 | 6 | 4 | FBBB, FCBB |
| FDC | 8 | 6 | 4 | FDB, FDC |
| DDDAA | 5 | 2 | 1 | DDD |
| EDDA | 9 | 4 | 2 | DDD, EDCA |
| EED | 6 | 3 | 2 | DDD |
| EEDA | 14 | 4 | 2 | DDD, EDCA |
| EEE | 4 | 2 | 1 | DDD |
| FCCB | 12 | 6 | 4 | FBBB, FCBB |
| FDD | 5 | 2 | 1 | FDC |
| FDDA | 12 | 3 | 1 | EDCA, FDC |
| FED | 8 | 2 | 1 | FDC |
| GDD | 5 | 1 | 0 | FDC |

Here is the lower bound without inferring rational rank from a modular zero. The Pieri counts of the full multiplication **domain** on the first six rows are $1,2,3,5,6,6$. On $DDCA$ the domain has dimension one and the codomain zero. The kernel there is at the lowest possible degree and closed under translations and lowerings. Its first translation to $EDCA$ is nonzero. This costs one of the five columns. The first six quotient dimensions are therefore at least $1,1,1,1,2,2$, attaining all upper bounds. At $FCBB$ and $FDC$ one copy is already a translation of $FBBB$ and $FDB$, respectively. At $EDCA$ there is no contributing lower type. Indeed its four one-box predecessors are $DDCA,ECCA,EDBA,EDC$, with zero quotient by the same deletion test.

Pass to the quotient by all translates of the degree-twelve part. This subspace is lowering invariant. The [nonrow identity](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) applies separately in this quotient and in the first translated subspace. Each lowest copy contributes once per admissible vertical strip. These give precisely the last column, reaching every upper bound. [deletion.py](deletion.py) performs the Pieri and minor calculations in both sections.

All six origins have zero Laurent evaluation on the relations. For $DDD$ the order-two destination $BBBBB$ is zero after the first hit. The other origins have no nonzero final destination. Translation of a zero relation is zero by simultaneous translation of the marked kernels. The differences are unchanged, each affine argument translates by the same amount and differentiation distributes over all factors. Multiplication preserves zero by associativity. In particular, at $FCCB$ the positive hooks give six coordinates, deletion gives four more and translations give two. None of the twelve can give the $EBBBB$ class after division.

## Common image

Choose independent diagonal recipes and append one extra recipe per component of the four simple-zero inputs. These columns are independent at the orthogonal reduction and after one division of the extra symplectic columns. The other constant relations vanish identically on both sides. Clearing lowest powers excludes additional Laurent relations. The common kernel therefore has dimension $44,566,382-42,281,318=2,285,064$.

In regular cohomology modulo torsion, the quotient by protected products is free of rank 70 on the orthogonal side. At the symplectic end it has the same free rank and
$$
(21+126+315+420)+(28+168)+(35+210)+42=1,365
$$
additional copies of $\mathbb Q[[\hbar]]/(\hbar)$. The full orthogonal regular cohomology before removal of torsion has 22,147 first targets of its own. Each positive factor in a proper product has level at least four. Through level 31 the factors have levels at most 27, where all survivors are in the marked span. This also excludes further proper products outside that span. At levels 30 and 31 the surviving inputs are too long to be single protected generators. The 70 components thus escape every proper product and every marked trace combination after division.
