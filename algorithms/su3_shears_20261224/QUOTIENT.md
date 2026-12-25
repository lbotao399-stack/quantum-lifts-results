# Why the whole family survives removing total derivatives

[Examples](README.md) · [Independent weight calculation](characters.py) · [Divided-slot checks](slots.py)

Let $E_2=H(H(Q_0),d_1)$ be the second page. Throughout, translations and replacements act on the full invariant jet polynomials, including all finite-colour relations. The hypotheses on the filtered supercharge are [those of the undotted product](../su3_edge_20261224/README.md).

## Projecting an image onto the kernel of the lowerings

Write $L_1,L_2,L_3$ for the odd flavour translations and $T_+,T_-$ for total spacetime derivatives. The [ordered kernels](../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels) commute in the graded sense with all five translations and their lowerings on each page. The same holds for the [two directions of Taylor shears](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). The corrected reverse shear induces just its leading replacement on the page. In particular a forward shear acts on a second image by its usual leading action, up to the odd sign. The source can be acted on together with any first correction.

Give a divided letter with total slot number $h>0$ and dotted orders $(p,q)$ squared norm $(h-1)!/(p!q!)$. Use orthogonal labels, a positive invariant colour form and the induced forms on symmetric and exterior powers. Each lowering removes one slot of its specified type with coefficient $h-1$ and the right contraction sign. With this auxiliary inner product it is adjoint to the corresponding translation. Indeed adding a dot supplies the new order in its direction, cancelled by the factorial in the norm. Adding a flavour has the same exterior sign as its removal. Opposite replacements are also adjoints. Passing to cohomology preserves these adjunctions since both operators in each pair preserve cycles and boundaries, first for $Q_0$, then for $d_1$. All splittings are in finite weight spaces. This is the [derivative argument](../collision_multiplets_20261224/JETS.md#a-functional-killing-all-derivatives-on-the-simple-factor) with the three odd translations included.

Take one of the [undotted flavour spaces](COUNTS.md#the-compact-input) and let $W$ denote its space of second images. We need the following two properties.

1. Every member is the second image of an undotted class. Thus it is killed by the two dotted lowerings and all reverse shears replacing a dot by a flavour.
2. $L_3L_2L_1$ is injective on $W$. Indeed retain only the prescribed degree of undifferentiated central scalars in the Levi projection. A translation on such a scalar creates a higher letter. No central nonscalar becomes a scalar by translation. Thus this coefficient of the triple translate is the old spectator polynomial times the triple translate in the [published simple-factor theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md#multiplets-and-survival). That theorem is injective on all six graviton components. The [flavour construction](../collision_multiplets_20261224/FLAVOUR.md) is injective on the retained coefficients and [different wall types](../root_collision_20261224/RANK_TWO.md) are separated before the test.

Let $\pi$ denote orthogonal projection on the common kernel of all five lowerings. Its kernel is the sum of the five translation images. Both spaces are preserved by the Taylor replacements, since the graded commutator of a replacement with a translation is a translation or zero, and the opposite replacement is its adjoint.

**Claim.** $\pi$ is injective on $W$. Indeed, if $\pi u=0$ for $u\in W$, applying $L_3L_2L_1$ kills all three odd translation images and sends the other two to total derivatives. But $L_3L_2L_1 u$ is itself a second image of an undotted source. Both dotted lowerings kill it, so it is orthogonal to both total derivative images. Thus it is zero and $u=0$ by property 2. This argument does not require $u=\pi u$.

## The six shears

Use the [transposed Taylor diagrams](../su_windows_20261220/PROOF.md#complete-character-and-finite-relations), with horizontal strips for flavours and vertical strips for dots. At fixed degree the Taylor action is a sum of covariant tensor representations. In particular its invariant subquotients are semisimple by signed Schur–Weyl duality in characteristic zero, or by the adjunction of opposite replacements. The shift of $d_2$ on a compact highest weight with undotted source rows $(a,b,c)$ is
$$
 (a,b,c)\longmapsto(a-2,b-2,c-2,2,2).
$$
Indeed every reverse shear kills the image, and its three flavour counts are reduced by two while both dotted orders are two. This determines the [flavour-first top](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts) in the target. Projection by $\pi$ preserves this statement and its multiplicity. In our family $c\ge8$.

For each such diagram the first three rows contain a rectangle of width two. The ordinary character in three flavour variables $x_i$ and two dot variables $z_\pm$ factors as the character of the compact top times
$$
 \prod_{\substack{i=1,2,3\\\mathrm{flavours}}}
 (1+z_+/x_i)(1+z_-/x_i).
$$
This is the rectangular hook Schur factorization. In detail for first rows $\mu_1,\mu_2,\mu_3$ and a tail of $h$ twos the factors are the Schur polynomial of rows $\mu_i-2$, the determinant $(z_+z_-)^h$ and $\prod_{i=1}^3(x_i+z_+)(x_i+z_-)$. One can also obtain this identity by the strip rule. Setting $x_i=-z_\sigma$ cancels those two letters in the generating function of the complete supersymmetric functions. The smaller hook cannot contain the rectangle, so each $x_i+z_\sigma$ divides the character. The least dotted degree is $2h$ and the largest is at most $2h+6$ by vertical strips. The quotient after all six factors is therefore fixed by the least dotted term.

The six forward shears anticommute and square to zero. The compact top generates by these shears, since all reverse shears kill it and even replacements can be commuted to the right. The displayed dimensions show that acting by the 64 ordered subsets on a basis gives independent vectors, including across all multiplicities. This proves independence **after projection**. Denote the generated Taylor module in the common lowering kernel by $M$.

## Adding three odd translations

We give details of the [translation injection](../su_windows_20261220/PROOF.md#taylor-lowering) including specialization to the two commuting dots. On $M$ of degree $d$ take the product of $r$ translations. The map from their graded symmetric degree $r$ tensored with $M$ to $E_2$ is injective. The three flavours are odd in this translation algebra and the two dotted labels are even. The hypothesis is that $M$ has no single-row **transposed** type, which follows here from the three long rows.

For the computation write $T_i,K_i$ for an append and a lowering at slot label $i$, including the odd translations in $T_i$. Let $p_i$ be one for flavour and zero for a dot. For $E^j{}_i$ replacing $i$ by $j$, the graded commutator on degree $d$ is
$$
 K_i T_j-(-1)^{p_i p_j}T_j K_i
 =d\,\mathbf1_{i=j}+(-1)^{p_i p_j}E^j{}_i .
$$
This follows by removing the appended slot or an old one on a single letter, then by graded Leibniz. Also $[E^j{}_i,T_k]_{\rm gr}=\mathbf1_{i=k} T_j$ with the indicator testing equality of slot labels. [The native test](slots.py) checks the first identity and adjoints on all letters through degree six.

If a relation exists, apply each lowering and use induction on $r$. The resulting tensors with $r-1$ new slots vanish. Reinsert the removed label into the graded symmetric product. On the original tensor the resulting operator is
$$
 r(d+r-1)\mathbf 1+
 \sum_{\substack{1\le i\le r,\ 1\le j\le d\\
                    \mathrm{new\ and\ old\ positions}}}
 (i,\ r+j)_{\rm gr},
$$
where each summand exchanges a new and an old tensor position with the Koszul sign. To see the coefficient, at the $i$th append from the left the degree term is $d+r-i$. Each of the $i-1$ preceding replacement terms adds one when commuted through that append. For the old-slot term the sign remaining after reinsertion is $(-1)^{pq+(p+q)s}$, with parities $p,q$ of the two exchanged slots and total intervening parity $s$. This is the signed exchange. The old module may be realized by its covariant tensor summands, so this computation of the sum uses only its Taylor representation. The sum commutes with permutations within each group of slots.

Each signed exchange is a self-adjoint involution. For $r>1$ the displayed operator is bounded below by $r(r-1)\mathbf1$. For $r=1$ a kernel would require eigenvalue minus one under exchange of the new slot with every old slot. These transpositions generate all permutations. The old slots would therefore be graded alternating, a row in the transposed convention. This proves injectivity.

## Ambient total derivatives

Let $M_r$ be the span from $r$ translations of $M$. Each lowering takes $M_r$ into $M_{r-1}$ by the commutator just proved and kills $M_0$. Consequently orthogonal projection on $M_r$ maps the image of either total derivative into that derivative of $M_{r-1}$. Indeed the orthogonal complement of $M_{r-1}$ maps into the orthogonal complement of $M_r$. The translation injection identifies those two derivative images in $M_r$ with all monomials containing a dotted append. The $r$-fold pure flavour translates remain independent in the quotient.

Finally use the **actual** unprojected images in $W$. After any shear sequence the difference from projection lies in the sum of all translation images. Applying $r$ odd translations to that difference gives a sum of $(r+1)$-fold translates. Such a sum is orthogonal to $M_r$ because any $r+1$ lowerings kill $M_r$. Thus the preceding projection tests the original images modulo arbitrary ambient total derivatives. At fixed final length and total slot count the family has only one value of $r$ by [the degree calculation](COUNTS.md#adding-the-weights). This proves the claimed independence.
