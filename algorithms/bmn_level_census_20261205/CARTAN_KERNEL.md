# A proper product class with zero Cartan restriction in $G_2$

At level 30, ordinary flavour weight $(9,3,3)$ and spin label $2J=3$, the rational classical cohomology has dimension 150. Restriction to the Cartan subalgebra has rank 149. The one-dimensional kernel is spanned by an explicit integral combination of universal proper products. [Boundary and product witnesses](data/column-G2-9-3-3.zip) · [Integral combination and coefficient minor](data/cartan-kernel-933.json)

## Full charge column

The native classical differential $Q_0$ lowers the spin label by one. The two ranks in each row come from nonzero minors of the incoming and outgoing maps. The proper-product lower bound at spin three uses noncommuting fields.

| $2J$ | Cochains | Incoming | Outgoing | Proper products modulo boundaries |
|---:|---:|---:|---:|---:|
| 0 | 1442 | 1442 | 0 | 0 |
| 1 | 8108 | 6566 | 1442 | 100 |
| 2 | 16591 | 10025 | 6566 | 0 |
| 3 | 18307 | 8132 | 10025 | 150 |
| 4 | 11191 | 3059 | 8132 | 0 |
| 5 | 3459 | 383 | 3059 | 17 |
| 6 | 383 | 0 | 383 | 0 |

At spin four, $11191-3059=8132$ proves that the 8132 independent images span the full incoming boundary space at spin three. Adjoin the closed products evaluated in the same noncommuting fields and the same exterior coordinates. The combined minor has order 8282 and determinant 209 modulo 251. Independent expansion of the native products into literal graded multitraces reproduces all 1534500 product coordinates in the minor's evaluation frame. Thus

$$
8282-8132=150=18307-8132-10025 .
$$

The same dimension identity holds in each row. The ordinary weight has zero fortuitous quotient and zero quotient by proper products at every spin. Weyl alternation with the previously certified more dominant weights gives multiplicities $0,0,0,6,0,6,0$ at highest weight $(9,3,3)$. [Column assembly](compact_column.py) · [Weyl alternation](three_flavour_inventory.py)

## Restriction

In the seven-dimensional representation, the three positive Cartan weights have coordinates $(1,0),(0,1),(-1,-1)$. The other four weights are their negatives and zero. Substitute two independent commuting coordinates for each even letter and two exterior coordinates for each odd letter. Each of the 150 product witnesses becomes a polynomial with integer coefficients. The coefficient matrix has 1108 columns. A minor of order 149 has determinant 420095 modulo 1000003. [Exact polynomial calculation](cartan_kernel.py)

The `relations` entry of the integral certificate gives the coefficients of a primitive integer relation, indexed by positions in the native `witnesses` list starting at zero. Every one of its 1108 Cartan coefficients vanishes. Its first coefficient is 15. Replacing that product by the relation in the noncommuting minor gives

$$
15\cdot209=3135=12\cdot251+123 .
$$

The resulting class survives modulo all incoming boundaries. Rank 149 and nullity one exhaust the 150-dimensional cohomology. [Joint noncommuting evaluation](product_quotient.py) · [All coefficients and the two determinants](data/cartan-kernel-933.json)

## Reproduction

Use the production checkout and prime-251 library from [the spin-seven calculation](SPIN_SEVEN.md#reproduction). The first command reconstructs the charge column, all native minors and the product certificates. The second computes the integral relation from the regenerated products.

~~~sh
python -B replay_column.py --repository "$production" --libraries "$scratch/lib" \
    --archive data/column-G2-9-3-3.zip --scratch "$scratch/933"
python -B cartan_kernel.py --repository "$production" --products "$scratch/933/products-at-3.json" \
    --review "$scratch/933/products-at-3-review.json" --out "$scratch/933/cartan-kernel.json"
cmp "$scratch/933/cartan-kernel.json" data/cartan-kernel-933.json
~~~
