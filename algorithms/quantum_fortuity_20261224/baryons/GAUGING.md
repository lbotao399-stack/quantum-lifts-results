# A neutral primary becomes a generator after finite gauging

[Current criterion](README.md) · [Extremal algebra](JETS.md) · [Full chiral algebra](AFFINE.md) · [Tests](gauging.py)

## A physical change of theory

In superconformal $SU(N)$ QCD, $N\ge3$, gauge the order-$d$ subgroup of faithful baryon number, $d\ge2$. It multiplies $b$ by $\exp(2\pi i/d)$ and $\widetilde b$ by its inverse. On quarks use the scalar matrix $\exp(2\pi i/(Nd))1_N$. Its $d$th power belongs to the gauge centre. A description of the disconnected gauge group on the hypermultiplets is
$$
 \{g\in U(N):(\det g)^d=1\}.
$$
Keep $d$ fixed when changing colour dimension. Use the ordinary symmetry-preserving finite gauging with no additional local sector. The hypermultiplet fermions pair in dual gauge representations and the two adjoint Weyl fermions are neutral under the extra scalar matrix. The action commutes with the supercharges. Flat finite bundles on the linking three-sphere are trivial. For local operators this prescription takes invariants, which commutes with cohomology by averaging. Line and surface defects are outside the comparison.

Both $P=b\widetilde b$ and $X=(\partial b)\widetilde b-b\,\partial\widetilde b$ survive unchanged. The mesons, the current $J$ and the charge comparison are also unchanged. In particular
$$
 P=\det M,\qquad J_1 X=2NP .
$$
The constituents of $X$ have disappeared. This leaves a fortuitous local generator at $E=2N+1$, $R=N$, spins $(1/2,1/2)$ and zero baryon number. It is a generator under each of the following two product tests. At higher derivatives these tests differ.

## Products that add the physical charges

Use the extremal charge of [the two old flavour blocks](JETS.md). A product attaining the bound at the sum of the physical $R$ weights must have extremal factors, since each factor separately has flavour charge at most $2R$. In this sector products and derivatives preserve the grading. Divide by all proper products and translations, as well as the extending mesons.

Write $x_*,y_*$ for the two determinant fugacities and $q$ for the derivative fugacity. The character of what remains is
$$
 \boxed{x_*y_*\frac{q}{1-q}
     +(x_*^d+y_*^d)\frac1{\prod_{s=2}^{d}(1-q^s)} .}
$$
In particular there is exactly one neutral generator at every positive derivative order $k$, represented by [the relative primary $X_k$](PRIMARY.md#the-operator). At three colours and $d=2$ the first neutral generator has energy seven. The two charged towers start at energy six and have one generator each at every even derivative order.

For the proof use the divided derivatives $b_i,\widetilde b_i$ of the two baryons. An invariant monomial has a difference of baryon and antibaryon counts divisible by $d$. Pair opposite signs until only one sign remains, then group equal signs by $d$. Thus before relations the only new indecomposables are
$$
 b_i\widetilde b_j,\qquad
 b_{i_1}\cdots b_{i_d},\qquad
 \widetilde b_{i_1}\cdots\widetilde b_{i_d}.
$$
All indices here label nonnegative derivative orders. No mesons can occur in these monomials after proper products are removed. The defining jet relations are invariant. Any invariant element of the ideal is a combination of them with invariant coefficients by finite averaging. Modulo products the only induced linear relations therefore set the sum of all split placements at each order equal to zero, because the differentiated meson determinant is decomposable.

At neutral order $k$ this leaves $k$ independent placements before removing translations. Translation is injective from order $k-1$ on the quotient for positive weights, by the conformally invariant orthogonal complement to the mesons. This leaves one class for $k\ge1$. For either pure sign the sorted orders give the partitions of $k$ into at most $d$ parts. Removing translations multiplies their series by $1-q$, proving the charged term. Every larger colour dimension has only mesons at the specified extremal charges. This calculation uses no conjecture on generation of the full Schur algebra.

In the connected theory the analogous quotient contains just the two undifferentiated baryons. **Fortuity of the neutral states survives finite gauging. Their primitivity changes.**

## Normal products in the full chiral algebra

Allow all Schur normal products and derivatives at fixed chiral weight $h=E-R$, without requiring the separate physical $R$ weights to add. Under the [affine decomposition](AFFINE.md) the minimal extra strong generators beyond the flavour currents are exactly three flavour multiplets. Let $\omega_N$ denote the middle fundamental weight of $SU(2N)$. Baryon charge is normalized to one on the elementary quark.

| Highest flavour | Baryon charge | $h$ | Highest component |
|---|---:|---:|---|
| $2\omega_N$ | $0$ | $N+1$ | $X+J_{-1}P/N$ |
| $d\omega_N$ | $Nd$ | $Nd/2$ | $b^d$ |
| $d\omega_N$ | $-Nd$ | $Nd/2$ | $\widetilde b^{\,d}$ |

In this table $X$ can replace the first entry since $J_{-1}P$ is a current product. The first charged states are at $Nd/2$ or higher by the affine bound. A product with both charge signs costs at least $Nd>N+1$. All neutral states below $N+1$ are in the current vacuum module. This proves necessity. The following nonzero coefficient proves sufficiency.

### Multiplying two affine primaries

Use $V_{a,b}$ for the [summed, oscillator-subtracted highest vector](AFFINE.md#constructing-the-primaries) with $a$ plus signs and $b$ minus signs. Thus its rectangle has row length $p=a+b$, its baryon charge is $N(a-b)$ and its weight is $Np/2+ab$. In particular $V_{1,0}$ and $V_{0,1}$ are the two baryons. For a second pair $a',b'$ set $p'=a'+b'$. In the product at positions $z,0$, the projection onto the highest line with combined counts is
$$
 \boxed{z^{ab'+ba'}\,(-1)^{ba'}
  \frac{\binom p b\binom{p'}{b'}}{\binom{p+p'}{b+b'}}\,V_{a+a',b+b'}.}
$$
This is a statement about that projection alone. For example, the coefficient in the product of the two opposite baryons is $1/2$ at order one. The coefficient in $V_{1,1}$ times itself is $-2/3$ at order two.

To verify the formula pair with the opposite lowest component at infinity. Use the [invariant sign tensor](AFFINE.md#removing-the-abelian-current-from-the-pole-calculation) for three clusters, two highest and one lowest. Give them formal two-component polarizations $x,y,t$. Write $x\wedge t=x_+t_- -x_-t_+$. The degrees $p,p',p+p'$ force the polarization polynomial to be a scalar times
$$
 (x\wedge t)^p(y\wedge t)^{p'} .
$$
Indeed the third cluster needs one pairing with each insertion in the first two. Restore the cross denominators and remove the within-cluster abelian oscillators as in [the two-point calculation](AFFINE.md#nonvanishing-and-splitting). The common scalar relative to the two-cluster calculation is obtained with all high signs positive and all low signs negative. At positions $1,0,\infty$ the two extreme powers multiply with coefficient one. This follows also by taking their regular product and pairing to the dual extreme power, whose weight is the sum of the first two.

For the specified counts the two binomial factors replace the single binomial for the combined cluster. The polarization signs and all cross signs involving the lowest cluster cancel in the ratio. The orientation between the two high clusters gives $(-1)^{ba'}$. The exponent is the difference of the three weights. The [grouped colour contractions](gauging.py) test this ratio with independent assignments before coincidence.

An invariant top satisfies $a-b\in d\mathbb Z$. When both counts are positive, factor off $(1,1)$. For a pure sign factor off $(d,0)$ or $(0,d)$. The displayed exponent is nonnegative, so the required coefficient is a normal product with a divided derivative on the left. Any remaining components at this weight are current descendants of lower tops. At equal baryon number the top weight increases strictly with rectangle length. The construction therefore proceeds by induction, including all flavour translates. This proves the minimal list.

The two counts are compatible. Forming an unrestricted chiral product and subsequently projecting to physical $R$ can [produce an entire neutral complement](PROJECTION.md#all-neutral-extremal-charges) from current expressions. That operation need not preserve rank comparison at the specified four-dimensional charges.
