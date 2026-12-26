# From invariant characters to the signed rational contour

[Regularity of the characters](REGULAR.md) · [Contour normalization](CHAMBERS.md) · [Independent checks](character.py) · [Results](character.txt)

This argument transfers a statement about possible poles. In particular we will not equate a whole five-dimensional partition function or its naive limit to a four-dimensional coefficient. The character insertion below separates the finite rational residues from all other contributions.

## Weight list

Use $V,W,X_i,I$ and the bilinear adjoints of [the matrix calculation](REGULAR.md). The torus of the connected isometry group of $V$ has $K$ variables $z_i$, where $\dim V=2K$ or $2K+1$. Put $z_i=\exp(\beta x_i)$ near the identity. For a gauge weight $\omega$ and an external additive label $a$ write the character factor as $1-z^\omega\exp(-\beta a)$. We use the following factors.

| Source | Position | External label |
|---|---|---|
| Self-adjoint endomorphisms | denominator | $\epsilon_1,\epsilon_2$ |
| Skew-adjoint endomorphisms | denominator | $\epsilon_3,\epsilon_4$ |
| $\operatorname{Hom}(W,V)$ | denominator | $(\epsilon_1+\epsilon_2)/2$ with framing weights |
| Nonzero skew-adjoint weights | numerator | $0$ |
| Skew-adjoint endomorphisms | numerator | $\epsilon_1+\epsilon_2$ |
| Self-adjoint endomorphisms | numerator | $\epsilon_1+\epsilon_3,\epsilon_1+\epsilon_4$ |
| $\operatorname{Hom}(W,V)$ | numerator | $(\epsilon_3-\epsilon_4)/2$ with framing weights |

The fourth row is the Weyl integration factor. The first three are the polynomial ring, and the last three are the alternating exterior factors. A Weyl-invariant Laurent polynomial insertion is a virtual character by the highest-weight theorem, so after division by the Weyl order its constant term against this list is covered by [the regularity argument](REGULAR.md). A rational linear combination is equally sufficient.

For clarity, both endomorphism spaces contain all weights $\pm x_i\pm x_j$ for $i<j$. Both have $\pm x_i$ also if $\dim V$ is odd. The space identified with the symmetric square has in addition $\pm 2x_i$. It is the skew-adjoint space for symplectic $V$ and the self-adjoint space for orthogonal $V$. The zero multiplicities are $K$ for skew-adjoint, $K+\nu$ for self-adjoint, where $\nu=\dim V-2K$. The framing weights use $\pm x_i$ and $\nu$ copies of zero, each combined with every weight of $W$.

Replace each factor by its linear term $a-\omega\cdot x$. Opposite weights give $a^2-(\omega\cdot x)^2$. The pair weights give exactly $V(x_i\pm x_j)$ of [the contour](PINCH.md), and in odd dimension also $V(x_i)$. The twice-coordinate weights give the fixed rational factor in $F(x_i)$ for even orthogonal framing and for symplectic framing. Odd orthogonal framing supplies the extra $(x_i^2-\mu^2)/(x_i^2-1)$, with $\mu=(\epsilon_3-\epsilon_4)/2$ when $\epsilon_1+\epsilon_2=2$. The other framing weights give the characteristic ratios, including the extra zero-site ratio in odd dimension. The zero endomorphism weights give
$$
\frac{(\epsilon_1+\epsilon_2)^K
 [(\epsilon_1+\epsilon_3)(\epsilon_1+\epsilon_4)]^{K+\nu}}
 {(\epsilon_1\epsilon_2)^{K+\nu}(\epsilon_3\epsilon_4)^K}.
$$
Thus with $\epsilon_1+\epsilon_2=2$ the linear product differs from the normalized integrand only by a nonzero numerical factor. We need only this proportionality for regularity. The actual coefficients in [the rectangle evaluation](ALL.md) always use [the specified prefactor](CHAMBERS.md). The number of numerator factors is exactly the number of denominator factors minus $K$.

## A finite Fourier insertion

Take a generic integer direction $\xi$ as in [the chamber formula](CHAMBERS.md), avoiding all proper spans of denominator weights. Insert
$$
z^{-N\xi}\prod_{i=1}^K(1+z_i)^M(1+z_i^{-1})^M
$$
with $2M$ larger than the total denominator count, and then $N$ a sufficiently large positive integer. Average over signed permutations. This is Weyl-invariant also in type $D$, and the weight list is invariant under the larger group. The constant term equals that for any one of the directions being averaged. The two integers are fixed before expanding in $\beta$.

Displace the external labels of all denominator factors independently at first. Give them positive real parts so the geometric series converge on the compact torus for real $\beta>0$. For an independent full set with rows $\omega$ forming a matrix $A$, the torus equations
$$
z^\omega=\exp(\beta a_\omega)
$$
have $|\det A|$ solutions. With just these denominators the constant term of the insertion times any fixed Laurent monomial $z^m$ (including a monomial from the product in the insertion) is obtained by solving $A^{\mathsf T}l=N\xi-m$. For large $N$ all entries of the real solution are positive precisely for $\xi$ in the positive cone of the rows. Outside the cone the coefficient vanishes. Inside, averaging $z_*^{m-N\xi}$ over the solutions $z_*$ gives exactly the coefficient, since the finite character sum is zero unless $l$ is integral.

For general independently displaced factors, partial fractions give the same formula at each full vertex, multiplying by the remaining regular factors evaluated there. In detail, any dependent set of rows has an integral relation. For generic labels the corresponding product of powers of the denominator monomials is a scalar different from one. Subtract one and telescope, allowing negative powers, to express one as a Laurent-polynomial combination of the denominators. Repetition leaves independent sets with numerator supports bounded independently of $N$. A proper span misses every translated $N\xi$ for large $N$. At a full vertex multiply the partial-fraction identity by its basis denominators and evaluate. Only that basis remains. This explains both the determinant average and the evaluation of the regular product. Gauge weight zero is an external factor throughout.

## The coefficient at the identity

Every basis solution has the form $z_*=\delta\exp(\beta x_*)$, with each $\delta_i=1$ or $-1$. Indeed the rows are single anchors of size one or two and signed edges. Trees propagate an anchor sign, and an unbalanced cycle fixes a square. This includes disconnected bases.

At any nonidentity $\delta$ the insertion vanishes to order at least $2M$ in $\beta$, more than all possible denominator powers at an independently displaced vertex. At $\delta=1$ the insertion tends to $4^{MK}$. The number of remaining denominator factors is exactly the numerator count. Hence the coefficient of $\beta^0$ at this vertex is the linearized regular product times $4^{MK}/|\det A|$ if $\xi$ lies in the cone, zero otherwise. The denominator convention $a-\omega\cdot x$ instead of $\omega\cdot x-a$ contributes the same $(-1)^K$ for every basis. This is precisely the rational chamber calculation, up to a nonzero common factor. Averaging over signed permutations gives the chamber functional used in the signed contour. The case $K=0$ just uses the zero-weight factors.

Finally, the coefficient identity survives restoring the tied labels. Before using any nonabelian invariance, the torus constant term with displaced factors is a finite sum of characters of fixed-weight modules in a polynomial ring, times exterior monomials. These modules are finite over the invariant monomial ring by torus invariant theory. Its nonconstant generator weights have strictly positive real part for the initial labels, including when the displacements are removed. Thus expansion in $\beta$ gives rational coefficients free of poles under this identification there. The rational contour also continues from these labels, by the finite-residue prescription of [the chamber calculation](CHAMBERS.md). Rational continuation proves their identity at generic labels after tying.

Now use the Weyl-invariant insertion and [the two restrictions](REGULAR.md). In each restriction the Hilbert denominator list stays nonzero as a list of linear weights at the indicated generic point, so taking the $\beta^0$ coefficient commutes with that restriction. This proves the asserted regularity of the rational signed contour itself.

## Exact comparisons

[The script](character.py) checks the trace pairing and the invariant subspace of the Jordan calculation over the integers. For the last test use the two-variable arrangement of [the Fourier calculation](PINCH.md#contour-identity) with separated generic positive labels. Retain the winding-two single factors, all pair factors, and two, three, four or six colours. Take the second Fourier frequency sufficiently large compared to the first, and both large compared to the degree of the insertion. Closing the first circle outside has no term at infinity. For a row $(i,j)$ with $i>0$ this gives $z_1=\delta_1\exp(\beta a/i) z_2^{-j/i}$ and a factor $1/i$. A second row $(k,l)$ now has winding $l-kj/i$ and label $b-ka/i$. Close the second circle outside with an infinitesimally positive log-radius, keeping positive ratios of label to winding. The residue factor is the reciprocal **signed** winding. In particular this procedure can include residues with negative second winding. The code counts the nonidentity signs and checks their strict vanishing order. After stripping the common insertion and the two external zero-weight powers, the result agrees with the independent continuous Fourier calculation in all twelve tests.
