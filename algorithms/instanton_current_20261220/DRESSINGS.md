# Independent decision by separated scalar insertions

Use the [registered alternative](REGISTRATION.md) on the same physical states, $Q=Q^4_-$, radial adjoint $S^-_4$, coupling, charge surfaces and unit vacuum. This calculation works with **constant** couplings. It uses neither chiral differentiation nor a sign choice for the instanton. The scalar Ward argument for the [perturbative survivor](../su3_primary_20261220/WARD.md) is prior input. Here we apply the argument to the transferred coefficient, with an explicit finite bound on the size of the scalar test.

## Transfer with both topological variables

Use the instanton and anti-instanton variables $e^{2\pi i\tau},e^{-2\pi i\bar\tau}$ with Laurent coefficients in $g_{\rm YM}$ and polynomials in $\log g_{\rm YM}$. Radial adjunction interchanges the variables. One can take a fraction field for rank tests. At any fixed physical charge first separate the free zero space, then use the invariant graph of the [perturbative Ward calculation](../su3_primary_20261220/WARD.md#the-finite-mixing-equations) for the charge divided by $g_{\rm YM}/(4\pi)$. Its limiting fibre is the full harmonic space of the bracket split $Q_0$.

The lift of this graph in the two variables uses the same graph equation. At each new total instanton degree the linear equation between the two blocks has invertible perturbative constant part, since one block of the divided positive operator has zero tree spectrum and the other strictly positive spectrum. This also holds at enlarged scalar charges where the first block need not stay harmonic perturbatively. Any off-diagonal intertwiner of that operator vanishes by the same linear equation. Consequently the charge, adjoint, and centralizer symmetries preserve the graph. The complement has the ordinary inverse-antibracket contraction. An effective charge on the graph therefore gives the cohomology coefficient, including the correction of all nonharmonic components. No inverse on a split perturbative zero eigenvalue is used. Denote the divided charge there by $q$.

For each stable classical direction, separate its single short factors at distinct points inside a sphere. The individual factors are the quadratic and cubic multiplets and their supersymmetry and translation descendants commuting with the charge. Use the same radial normal products as in the input calculation. Every bra of the form $\langle q^\dagger w|$ pairs to zero with such an insertion. The graph includes **all** bras $w$, whether BPS or long at positive order. At the tree end these functionals are the radial pairings with the ordinary stable products by the [free contraction and energy selection](../su3_primary_20261220/WARD.md#two-separated-ward-tests). The corresponding independent minor stays invertible over the fraction field. Hence at any shifted source the rank of the charge to the corresponding targets is bounded by the classical dimension **outside** the stable span. At a first new coefficient on a perturbatively harmonic source space this also kills the stable sources themselves, by taking the leading coefficient of the same pairings.

## A finite bound independent of the added scalar degree

Use $X=\gamma^1$ in the canonical Taylor dictionary. An insertion of $i$ copies of $\operatorname{Tr}(X^2)$ and $l$ copies of $\operatorname{Tr}(X^3)$ increases $R_1$ by $n=2i+3l$. At fixed $R_2+J_L=R_3+J_L=4$ and zero dotted magnetic weight, the transverse Taylor counts, omitting flavour one, are
$$
(s,s,4-s,4-s),\qquad 0\le s\le4 .
$$
For an upper bound keep **both** signs and all lengths at each such count. Every letter other than $X$ costs at least one of the eight transverse slots.

The cochains at a fixed transverse count, with arbitrary flavour-one degree, are finite free graded modules over
$$
\mathbb C[\operatorname{Tr}(X^2),\operatorname{Tr}(X^3)].
$$
Here are the freeness and degree details.

* The two invariants are algebraically independent by restriction to traceless diagonal matrices. They are a regular sequence on polynomials on traceless matrices. The nondegenerate rank-eight quadric is irreducible, and the cubic is nonzero modulo it, as seen on the three cube roots of unity. A graded equivariant complement to the ideal of these two invariants multiplied by the invariant polynomial ring spans the whole polynomial space by induction in degree. Its Hilbert series is the whole series, by the two successive exact multiplication sequences. Thus it maps isomorphically. Tensor with the finite transverse monomials, then take reductive invariants degree by degree. This proves freeness.
* Polarize all matrix variables before imposing their permutation signs. Contractions are products of traces, since each matrix has one defining and one dual slot. A trace with transverse letters has one intervening string of $X$ per such letter. Cayley–Hamilton reduces each string to degree at most two over the invariant ring. A transverse letter may itself contain one flavour-one slot. Pure $X$ traces are in the ring. A homogeneous basis can therefore be taken in degrees $0$ through $3\cdot8=24$.
* Over the field of invariant fractions, diagonalize $X$ on the ordered eigenvalue cover. With the eigenvalues distinct the remaining continuous gauge symmetry is the torus. The finite permutation descent preserves dimension over the descended field. The rank is thus the zero-weight dimension of the transverse monomials. The two transverse flavour degrees in **one** jet are each zero or one. Both dotted degrees are unrestricted. For each nonzero transverse letter type without the first flavour, adding that flavour gives the other parity with the same torus weights. At fixed torus weight and transverse monomial $u$ the series is $(1+u)/(1-u)$. There are two zero weights and the six roots of the adjoint. [review.py](review.py) multiplies these series with the torus weights and independently computes both ranks by logarithmic differentiation, retaining the weights of traceless matrix entries in the zero-weight calculation.

| $s$ | All transverse monomials | Rank on the ordered cover |
|---:|---:|---:|
| 0 | 17,779,456 | 849,076 |
| 1 | 369,459,968 | 18,499,040 |
| 2 | 1,088,511,104 | 56,532,284 |
| 3 | 635,562,000 | 33,952,860 |
| 4 | 52,167,824 | 2,848,748 |
| Total | 2,163,480,352 | 112,682,008 |

Over that field every class is stable by the [off-diagonal pair contraction and Vandermonde argument](../su3_primary_20261220/WARD.md#a-uniform-bound-at-large-r_1). In detail one pairs each off-diagonal jet with the split of the jet having the additional first flavour. The diagonal difference multiplying the leading term is invertible. Smaller transverse costs make the change triangular. On the diagonal the two traces against $X$ and $X^2$ recover a traceless jet. They are obtained from the basic rows by polarization and Taylor translation, subtracting products of lower-cost jets. Induction expresses every diagonal monomial using stable factors, each of positive transverse cost and each of first degree at most three, with coefficients in the field of eigenvalues. Descent gives the same span over invariant fractions. Thus a spanning list of **stable cohomology** over the field comes from genuine polynomial stable products of first degree at most 24. This is only a statement over the field. No injectivity on the original integral module has been inferred.

For a free cochain module of rank $r$ at one length take independent outgoing images of its basis columns over the fraction field. In the same cochain module take independent incoming images and extend them by the stable list to a basis of cycles over the field. The total count in these three lists is $r$. All degrees are between zero and 24 since the split preserves Taylor counts. Independence persists on polynomial multiples. At first degree $m$ let $p(m)$ count pairs $2i+3l=m$ of nonnegative integers, zero for $m<0$. Thus
$$
p(m)=\lfloor m/6\rfloor+\mathbf 1_{m\bmod6\ne1}\quad(m\ge0),\qquad
\max_{0\le h\le24}p(m-h)-\min_{0\le h\le24}p(m-h)\le 5 .
$$
The full cochain count is at most $r$ times the maximum. The outgoing rank plus the joint rank of incoming and stable columns is at least $r$ times the minimum. Subtraction bounds the nonstable dimension by $5r$. In particular for any added scalar degree the shifted charge matrix has rank at most
$$
5\cdot112682008=563410040 .
$$
This loose bound needs no estimate of a torsion exponent.

## The coefficient test

Consider the least level through 30 at which the graph action is nonzero and select its first nonzero term in total instanton degree, then instanton exponent within that degree, then coupling power and log degree. At a fixed first topological monomial take the lowest power and its highest log coefficient. The product ordering is additive. The perturbative part is zero by the physical input. Suppose the resulting image $z$ of a harmonic column $v$ is nonzero on the diagonal jets. Insert the two scalar traces on strictly nested spheres with the [unit angular measures](../physical_diagnostic_20261204/README.md#3-physical-multiplication-without-a-coincident-product-convention), in the same order at every pair $(i,l)$. Write $M_{i,l}$ for the separated insertion. The exact constant-coupling Ward identity gives
$$
\langle w|M_{i,l}q|v\rangle=\langle q^\dagger w|M_{i,l}|v\rangle .
$$
Both endpoints are complete renormalized graph states. Use every row $w$ of the shifted target graph. At the first term on the left these are exactly the tree radial pairings against $\operatorname{Tr}(X^2)^i\operatorname{Tr}(X^3)^l z$. There is no contraction with the added scalars, and the free energy fixes the Taylor power. Restriction to diagonal jets kills every boundary. A nonzero polynomial in the two traces cannot annihilate a nonzero diagonal polynomial, even with exterior generators, as is seen on a nonzero exterior coefficient.

Choose the single finite shift
$$
n=6\cdot563410040=3380460240,\qquad p(n)=563410041 .
$$
The left matrix has independent columns by the preceding polynomial test and the nonsingular tree radial form. The minor at the first term gives a nonzero leading minor over the fraction field. On the right the row dependence factors through $q^\dagger$ at the shifted source and thus has rank at most $563410040$. This is a contradiction. The numbers here are analytic bounds. No finite computation with billions of insertions is assumed.

## Returning to the channel

A first nonzero map commutes in the graded sense with the tree centralizer. It kills all raisings from lower levels and its image is killed by every lowering. The stable source test leaves only the two excess lowest multiplicities. The independent native reconstruction in [review.py](review.py) gives

| Level | Twice left spins | Harmonic counts | Lowest | Stable lowest |
|---:|---|---|---|---|
| 24 | 4, 3, 2 | 20, 27, 2 | 0, 2, 0 | 0, 1, 0 |
| 30 | 6, 5, 4 | 268, 560, 644 | 1, 14, 8 | 1, 13, 8 |

At 24 there is no adjacent primary. At 30 all eight possible outgoing lowest directions lie in the multiplicity of dimension $18$ at transposed Taylor diagram $(5,2,2,2,2)$ and length nine. The [Cartan replay](../frontier_20261220/targets.py) has rank 18 there, retaining all ten translations. Thus the required invisible image is zero. This excludes the proposed first term. It includes the conjugate orientation and mixed orders under the same sector-expansion hypotheses. The separate chiral calculation has a different domain.

The nested spheres keep the scalar insertions off both current surfaces and both external normal products. No contact is discarded by using a coincident product formula. The physical endpoints, forms and perturbative conversion are those of the [primary packet](../su3_primary_20261220/README.md). The only current crossing is the ordinary Ward action on a separated short scalar, which vanishes. Thus this proof is independent of the marked current, the variation of the instanton measure and the assignment of chiral versus antichiral tangent.
