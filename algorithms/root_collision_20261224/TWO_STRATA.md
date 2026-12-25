# Comparing the actual second ranks at the two weak ends

[Question](TWO_STRATA_TEST.md) · [Root images](TRANSFER.md) · [Main results](README.md)

Take $SO(2r+1)$ and $Sp(r)=USp(2r)$, $r\ge3$, in the same formal complex. Write $b_r(k),c_r(k)$ for the **full ranks of $d_2$** on the specified weight pair at the two ends. They include all sources in these weights and the quotient by all first images. For each $\epsilon=0,1$ and each residue class of $d$ modulo $\operatorname{lcm}(1,\ldots,r)$ the following holds for all sufficiently large $d$:
$$
 \boxed{b_r(2d+\epsilon)-c_r(2d+\epsilon)
       \ \text{is polynomial in }d\text{ of degree at most }r-4.}
$$
A negative bound means the polynomial is zero. In particular at **rank three the two actual ranks agree eventually**, including the sector with odd $k$. The result gives no starting index for this equality.

## Wall terms and lower-dimensional errors

Use diagonal scalar pairs $\pm x_i$ in the defining representations, with one extra zero for the orthogonal group. The invariant ring $A$ on the first scalar is the polynomial ring in the elementary symmetric functions of the $x_i^2$. For the two parities of $k$ separately, use degree $d=(k-\epsilon)/2$. Then $A$ has generator degrees $1,\ldots,r$. For both algebras the target of the [coefficient map](TRANSFER.md#the-whole-detected-module) is the following same sum of two normal rings.

| Wall | Free symmetric variables | Degrees in $d$ |
|---|---|---|
| $x_1=0$ | elementary symmetric polynomials of $x_2^2,\ldots,x_r^2$ | $1,\ldots,r-1$ |
| $x_1=x_2=t$ | $t^2$ and elementary symmetric polynomials of $x_3^2,\ldots,x_r^2$ | $1,1,2,\ldots,r-2$ |

The stabilizers consist of signed permutations of the free coordinates, with a simultaneous sign on the equal pair. In particular the target has only even $k$. Its Hilbert series in this parity is
$$
 \frac{1}{\prod_{i=1}^{r-1}(1-z^i)}
 +\frac{1}{(1-z)\prod_{i=1}^{r-2}(1-z^i)} .
$$
Here $i$ labels the generator degrees. The leading coefficient of its eventual quasipolynomial is $r/((r-1)!(r-2)!)$ in degree $r-2$. This is already the leading coefficient of each actual rank at even $k$ since the kernel and cokernel of the coefficient map have dimension at most $r-2$. For odd $k$ the ranks have eventual degree at most $r-3$.

To compare the next term we must check the lengths of the **kernel and cokernel separately** in codimension two. One generic rank for each root type would not suffice.

## The transverse comparison

Fix a codimension-two intersection $F$ of root hyperplanes. At its generic point the pointwise Weyl stabilizer $W_L$ is the Weyl group of the semisimple part of the scalar centralizer $\mathfrak l$. Pass to the [étale scalar extension](SLICE.md#page-maps-and-fibres) at the selected lift. In coordinates split the Cartan as $F$ and its orthogonal plane. The resulting local ring has coefficient field $\mathbb C(F)$ and is the invariant polynomial ring of the transverse plane localized at its origin. Indeed one localizes $\mathbb C[\mathfrak h]^{W_L}$ at the ideal of this plane's origin. This extension preserves lengths.

The entire image module becomes the image module of the Levi over this ring, retaining the free central letters. This follows on both pages from the classical slice isomorphism and the chain map. The target of the coefficient map becomes the sum of the normalizations of the transverse discriminant branches. To see this, normalization commutes with the étale extension here. Its base change is finite, normal by étaleness over the original normal rings and birational componentwise by restriction to single collisions. The surviving branches correspond to the $W_L$-orbits of hyperplanes containing $F$. The resulting map is precisely the coefficient map obtained by restricting the Levi to these rank-one factors. On original classes ordinary successive restriction is the same substitution on the first page and therefore on the second page. Scalar coefficients in the extension are evaluated on each wall. These two facts identify the maps on every tensor, including sums of products with central jets.

The possible centralizers are exhaustive from the signed permutation description. A zero block of size $s$ costs $s$ equations, a nonzero equal block of size $m$ up to signs costs $m-1$. Omit unused central lines.

| Two equations | Semisimple algebra at the orthogonal end | Semisimple algebra at the symplectic end |
|---|---|---|
| Three equal nonzero pairs | $A_2$ | $A_2$ |
| Two disjoint equal pairs, or one zero and one equal pair | $A_1+A_1$ | $A_1+A_1$ |
| Two zero pairs | $B_2$ | $C_2$ |

For the first row the algebras and Cartans identify directly. For the second row use the rank-one Lie isomorphism on a zero factor if present. For the last row the [exterior-square identification](../centralizer_20261222/VACUA.md#the-first-two-zero-blocks) takes symplectic coordinates $(u,v)$ to orthogonal coordinates $(u+v,u-v)$. It permutes the two wall types in that plane. Apply this change on the **transverse local ring** fixing $\mathbb C(F)$. The comparison only requires length in this ring, not an identification of named scalar traces.

For each simple factor with form ratio $a$ under the Lie isomorphism, multiply a divided jet of plus order $n_+$ by $a^{n_+}$ after pullback. The inherited order-$n$ operation carried $a^{-n}$ and every order adds $n$ plus dots. This is the [intertwiner in the original units](../centralizer_20261222/VACUA.md#the-first-two-zero-blocks). Connected colour precludes mixed fans. On a further restriction to a wall the simple root factor has the same form ratio. Its surviving coefficient is independent of every dotted central variable, so the choices on free dotted jets cannot alter that coefficient. Changing the two-colour basis can only change the chosen nonzero line generator by a unit. Thus the local coefficient maps at the two ends are isomorphic up to a permutation of branches and units. In particular the two kernels have equal lengths, as do the two cokernels.

## The parity of the localized modules

Length of the ungraded module alone would not distinguish the two values of $\epsilon$. On the original complex multiply by $(-1)^{\theta_1}$. This preserves the classical split and the second differential and negates the first differential, so it acts on all the spaces needed for the comparison. On both source and target of $d_2$ it has value $(-1)^k$. Its action is $A$-linear. Extend it linearly over the chosen local ring.

On the Levi this extension is implemented by multiplying by $(-1)^{\theta_1}$ and then acting by a representative of the Weyl element $-1$ on the full Cartan. This element exists in both signed groups. It normalizes the Levi, acts trivially on classes restricted from the full invariant theory and cancels the sign on every first-scalar coordinate. This proves the asserted implementation also on scalar multiples. On the free centre it acts by inversion, and on each simple root system it gives Cartan inversion. Under the transverse Lie isomorphisms these latter automorphisms agree up to an inner transformation. Indeed the quotient of two implementations fixes the Cartan pointwise and scales simple root vectors by nonzero constants, realizable by torus conjugation. The jet scaling commutes with both actions. On the normalized wall coefficient ring the combined operation is the identity.

Consequently the local isomorphisms also give equality of kernel and cokernel lengths in **each parity**. This includes the $A_2$ factor where Cartan inversion need not be inner on the factor itself.

## Passing from local lengths to ranks

Take graded prime filtrations of the four error modules in either parity. Each codimension-two prime occurs with multiplicity equal to the length just computed, since the supports have codimension at least two. These primes are the images of the listed flats. At any of them the degree-one element $x_1^2+\cdots+x_r^2$ is nonzero, as the flat contains a nonzero real point. Its multiplication on the prime quotient is injective. The quotient by this element has dimension at most $r-3$, so away from $z=1$ the Hilbert series of the prime quotient has pole orders at most $r-3$.

At $z=1$ its possible pole of order $r-2$ cancels between the two ends by equal lengths. Grading shifts multiply by powers of $z$ and leave that coefficient unchanged. Terms supported in smaller dimension have pole order at most $r-3$ everywhere. These pole bounds follow, for example, by taking a common-degree Veronese polynomial subring in the generators of $A$ and applying the graded dimension theorem on each residue. Since the target Hilbert series cancel exactly, all remaining poles of the difference have order at most $r-3$, proving the stated degree bound.

The argument compares one sequence of perturbative ranks at the two formal weak ends. It does not determine the rest of the spectrum, the physical strong-coupling map, or the lower-order terms supported at three or more simultaneous equations.
