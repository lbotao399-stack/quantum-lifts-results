# A finite-radius geometric measure and a spin test in five dimensions

[Question](../CIRCLE_TEST.md) · [Four-dimensional construction](GEOMETRY.md) · [Independent blowup argument](BLOWUP.md) · [Symbolic test](circle.py) · [Transcript](circle.txt)

Use the circle, rotations, mass and Coulomb conventions of [the blowup calculation](BLOWUP.md). There is a geometric realization of the **second row** of its table that requires no blowup identity. We describe a sufficient condition on smooth models over the Uhlenbeck space, then compare this derivative with published spin multiplicities. Physical identification at general charge remains an input.

## Sufficient conditions on a model

At each charge choose an equivariant smooth variety $Y$ proper over the [full framed instanton space](GEOMETRY.md#the-measure), isomorphic over the open bundle stratum. Require the image of the derivative of the map at each point to contain the tangent to the symplectic leaf of its image. One can also add a finite linear combination of such smooth sources over proper leaf closures, with the same tangent condition. For instance canonical resolutions functorial under local smooth isomorphisms have this property. Indeed the local Hamiltonian flows preserving the closure lift, so their derivatives give the required tangent vectors. Here one can use [Bierstone–Milman, Theorem 1.1 and the analytic version preceding it](https://arxiv.org/abs/math/0702375), using the family of local isomorphisms over the time parameter. Alternatively impose the tangent condition directly.

On a source of dimension $d$ take the localized equivariant Euler characteristic of
$$
 e^{dM/2}\,\Lambda_{-e^{-M}} T^*Y,
 \qquad
 \Lambda_z V=\sum_{\substack{0\le j\le\dim V\\\text{exterior degrees}}}z^j\Lambda^j V .
$$
The smooth isolated fixed-point factor is $\prod_w\frac{[w+M]}{[w]}$, where $[w]=2\sinh(w/2)$ and the quotient is taken for each tangent weight. On a compact fixed component the same moving factors occur with the ordinary bundle parts retained. The index is defined by fixed-locus localization. All fully fixed components are proper over the unique fixed point $o$. This normalization converts each linear weight of (24) to the hyperbolic sine in the smooth fixed-point formula.

## Possible poles in the character torus

Work over the complexified representation ring, allowing a finite cover for half-characters. For any irreducible factor of $1-e^{-L}$ use the subgroup on which exactly the characters becoming one at the generic point of that divisor are trivial. Its identity component is $(\ker L)^0$. This is equivariant $K$-theory concentration, or one may again stratify by stabilizer as in [the Chow argument](GEOMETRY.md#residues-without-smoothness-of-the-compactification). Off the fixed locus there is on each piece a character trivial on the stabilizer with $1-e^{-\chi}$ a unit at the divisor. The corresponding line bundle trivializes on the open quotient charts, so multiplication by this difference kills the groups there. Localization for the remaining complement proves concentration. The same argument away from all character divisors gives the usual localized integral.

The connected fixed locus on the base off $o$ for framing-dependent divisors is empty or a single orbit as in [(29)](ORBITS.md). The **full** subgroup fixes that orbit precisely when its actual coordinate character $v+pE+qF$ becomes one multiplicatively on the divisor. Its normalized line closure contributes
$$
 \frac1{1-e^{-v-pE-qF}},
$$
by the geometric series of coordinate functions. Push this class from the normalization, which is an isomorphism on the orbit. The representation ring on the orbit is the quotient by $1-e^{-v-pE-qF}$, even with a finite component of the stabilizer. After subtracting a lift of its coefficient times the pushed line class, the remainder comes from $o$ over the local ring. The binomial has simple factors. This proves simplicity and treats all components without dividing a weight by a common factor.

The translation quotients give the mass zeros. More explicitly, on a fibre over a fixed base point split off the leaf translation weights from the ambient tangent representation of the subgroup. Compose the derivative of the map with this projection. The tangent condition gives a surjection onto the constant translation bundle over that fibre, hence a factor of the exterior polynomial for each weight. The same construction on a punctured orbit uses the associated bundles of its stabilizer. Localization denominators do not involve $M$. At $o$ there is a pair $E,F$, so each positive charge vanishes at $M=-F$. On a mixed orbit there are **two** pairs and the first mass derivative of its pole coefficient vanishes as well.

Consequently only the smooth orbit at $k=n_\alpha pq$ contributes a pole. In the Euler quotient remove the orbit factor in the denominator and differentiate the unique numerator with weight $F$. Since $[x]'|_{x=0}=1$, the [two telescoping products](TANGENT.md#differentiate-the-euler-numerator) go through unchanged with $x$ replaced by $[x]$. The axial quotient is $[t-s]/[s+t]$. Every nonaxial pair contributes $[b+m_\beta s][b+m_\beta t]/([b][b+m_\beta h])$. These give exactly the second row in [the answer](BLOWUP.md#answer).

Finally the response is bounded at generic chamber infinity. Localize on the smooth sources and then take a generic large real framing ray. Ratios of moving factors tend to finite exponential constants for nonzero framing weight, and the remaining factors are independent of the framing scale. For components of positive dimension the ordinary nilpotent Chern degrees give the same bound by expansion of the denominators. Thus the remaining Laurent polynomial is constant. The derivative is unchanged in the charged logarithm after subtracting its positive-chamber value because every positive charge vanishes at this mass. The argument needs no charge-independent choice of boundary multiplicities.

## Ordinary spin trace for the exceptional adjoint theory

The independent input is [Kim, Kim, Kim and Lee, (3.5), §5.1.10 and Table 24](https://arxiv.org/abs/2101.00023). The grading is instanton number $k$, electric degrees $(i,j)$ in the short and long simple roots respectively, and mass degree $d$. Use $A=e^{E/2}, B=e^{F/2}$. For spins $j_l,j_r$ the character of one state at positive mass degree, including its opposite, contributes at $\mu=(E-F)/2$
$$
 \frac{(-1)^{2j_l+2j_r}
 \chi_{j_l}(A/B)\chi_{j_r}(AB)}
 {(A-A^{-1})(B-B^{-1})}
 \ d\big((A/B)^d-(B/A)^d\big)
$$
to the single-cover derivative. Here $\chi_j(x)=x^{-2j}+x^{-2j+2}+\cdots+x^{2j}$. For each common divisor of the three charge labels use the reduced charges and raise $A,B$ to the cover power. The factor from the derivative cancels the logarithmic cover denominator. Neutral degrees are removed by the chosen normalization.

[The script](circle.py) enters the doubled spins and all 30 nonnegative-mass rows from Table 24, including degree zero. It verifies the vanishing of the charged trace at the special mass and compares the derivative as an identity in $\mathbb Q(A,B)$. On the other side it expands the root factors directly in the two electric fugacities. There are eleven nonneutral sectors in the stated ranges, eight populated and three empty. All agree. For instance the $(k,i,j)=(1,0,1)$ derivative is
$$
 A^2-A^{-2}-B^2+B^{-2}.
$$
The $(1,1,0)$ and $(2,1,0)$ derivatives vanish. The first short charge is three, outside this spin table. The test concerns a signed trace and cannot reconstruct the individual spins from its derivative.

With Python 3.11 or later and SymPy, run

~~~sh
set -eo pipefail
python3 -Bu circle.py | diff -u circle.txt -
~~~
