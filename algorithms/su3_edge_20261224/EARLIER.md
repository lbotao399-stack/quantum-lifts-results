# What the shorter extension proves at level 70

[Product at 72](README.md) · [Extension](EXTENSION.md) · [Remaining diagonal test](preceding.py) · [Explicit extra relations](lowerings.tsv)

The [corrected Cartan calculation](../duality_20261225/diagonal/README.md) resolves this test and proves a nonzero second image. The original upper bound follows.

The first row of the extension theorem with $B=8$ gives a classical class with
$$
 (19,8,8;0,0)_{22},\qquad C=-1,\qquad \rho[U]=t^9 w^2 O_1.
$$
It may be chosen flavour highest. The published block first image vanishes. Its global first target has $(18,7,7;1,1)_{22}$, sign minus. In the [comparison](../su3_lower_20261224/README.md#lifting-the-source-directly) the opposite-sign injection bound is 21 and the cone bound is 22, both at most $18+4$. Thus only the preceding diagonal quotient at length 21 can obstruct this first equation.

At that length [the same diagonal algorithm](../su3_residue_20261224/DIAGONAL.md) enumerates 726 species lists with 498208 reflected monomials. The 97699 unmatched nonsymmetric rows leave 68 free entries before the compatibility equations of rank ten. Here the full length is used in every product remainder. The [55 extra columns](lowerings.tsv) have independent values on the remaining modular dual. The resulting rational upper bound on the possible highest quotient is
$$
 68-10-55=3 .
$$
In the file the letter labels are those of [the earlier word order](../su3_residue_20261224/DIAGONAL.md#word-order-and-quadratic-products). An arrow replaces its first slot by its second, with the graded Leibniz sign. A swap adds the image of the indicated word under interchanging the two dots or flavours two and three. These sums are orthogonal to the desired class. A spin singlet at dotted weight $(1,1)$ has exchange eigenvalue minus, as does a flavour singlet on slots two and three at weight $(7,7)$ by the seventh determinant power. The additional columns thus use only the annihilations from [the highest-vector proof](../su3_residue_20261224/FIRST.md#which-part-of-the-first-target-is-needed).

The three dimensions are an upper bound. The upper bound alone establishes neither that these directions are polynomial classes nor that the actual first image pairs with any of them. If the first equation can be solved, the block detector already forces a nonzero second differential to $(17,6,6;2,2)_{21}$. This conditional pair is excluded from the counts.
