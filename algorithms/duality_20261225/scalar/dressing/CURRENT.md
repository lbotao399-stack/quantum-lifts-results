# A quartic current determines the scalar relations

[Scalar module](../README.md) · [The fifteen relations](../../mixed/README.md) · [Exact linear algebra](relations.py) · [Degree four at eight symplectic colours](README.md) · [Degree four at nine orthogonal colours](orthogonal/README.md)

Work in the same ordered relative theory, at either $SO(9)$ or $Sp(4)$. Use the quotient by the marked span over the Laurent field. Write $V$ for the space of the three scalar polarizations and $P_4(v^3)$ for the first primitive at level 30 with its common fourth determinant suppressed. For $v\in V$ write $X_v$ for the corresponding scalar. Use defining traces throughout.

## Removing descendants

Let $u\in V$ and $\ell\in V^*$ with $\ell(u)=0$. Use the [quartic current](../../../so9_sp4_marked_20261221/CURRENT.md) with moving insertion
$$
 \frac14\int d^3\theta\,\theta_\ell
       \operatorname{Tr}\big(C(\partial_{\theta_u} C)^3\big).
$$
Here $C$ is the odd superfield, $\theta_\ell$ the linear odd coordinate and $\partial_{\theta_u}$ the left derivative. Denote the dressed bracket action by $\delta_{u,\ell}$. The [two-insertion and marked-edge identities](../../../so_sp_product_map_20261221/SHEAR.md) make it an even derivation on cohomology preserving the marked span. The common nonzero colour-form factor in this action multiplies every term in the following derivation equations and cancels from them.

On each polarized scalar trace the operation substitutes
$$
 X_w\longmapsto \ell(w)X_u^3
$$
in one position at a time. For a pure power with $\ell(w)\ne0$ use the two flavours $u,w$ and a third one in the kernel of $\ell$. The third flavour count is zero at tree level. Positive graphs would subtract one of each flavour at every loop. For $\ell(w)=0$ the component along the missing input flavour would already be negative at tree level. This proves the substitution on powers and hence on every polarization. Reordering adjacent scalars within the resulting two-flavour trace is a split boundary using the exterior pair. No higher obstruction occurs in the absent flavour.

Fix either dot. Use the [reverse Taylor operation](../../../so7_sp3_window_20261221/MOMENTS.md) replacing it by flavour $i$ at tree order. The commutator with the quartic action is the same signed first moment of the quartic insertion **without** $\theta_\ell$, multiplied by $\ell(e_i)$, where $e_i$ is the corresponding basis vector of $V$. To see this, keep the free even spectator on the quadratic current for the reverse operation throughout twisted Jacobi. Its bracket with the quartic insertion is rooted at the latter. At positive order $n$, before component extraction, the count of remaining odd differences is at least
$$
 3(2n+1)-3n-(n+1)-1=2n+1 .
$$
In this count first integrate the $u$ coordinate of the quartic to write it as a translated single graviton. The quadratic current has both slots contracted. Only three independent relative odd coordinates remain after the cubic integrations. At $n=1$ the triangle pairs symmetric slots of the quartic with an antisymmetric colour bracket. These are exactly the [two vanishings on single generators](../../../so7_sp3_window_20261221/MOMENTS.md#no-added-terms-on-single-generators), unaffected by the spectator. At tree level the action on the integrated expression is the spectator times $\partial_{\theta_i} C$ extended to the fields. Odd integration by parts transfers the derivative to $\theta_\ell$. This gives the asserted factor, with the same orientation for every $\ell$. Taking the first spectator jet in Jacobi now gives the commutator. In the channel with the quadratic at the root its spectator has no displacement. Only vanishing of this commutator on the primitive is needed.

Each such reverse operation kills the primitive in the quotient since the level drops below 30. For fixed $u,v$ choose a nonzero $\ell$ annihilating both. The weight of $\delta_{u,\ell}P_4(v^3)$ in a frame with $u,v$ in the first two directions has third entry three in $R_i+J_L$ charges. The [level-34 table](../../level34/data/compact.csv) at $2J_L=2$, right spin zero, has only
$$
 (9,4,4),\quad (8,5,4),\quad (7,6,4),\quad (6,6,5)
$$
outside the marked span. No weight of any of these has an entry below four. Thus this action vanishes in the quotient. The commutator with a reverse operation for which $\ell(e_i)\ne0$ shows that the first moment **independent of $\ell$** kills $P_4(v^3)$ there. Returning to the commutator proves that every reverse operation kills the varied primitive in the quotient. In particular the tree substitution $\bar P_0$ kills its first nonzero reduction $[\,\cdot\,]_{\rm lead}$, if one exists. Thus
$$
 \bar P_0\, [\delta_{u,\ell}P_4(v^3)]_{\rm lead}=0
$$
in the quotient for every allowed $\ell$, every $i$ and both dots.

Take a first nonzero regular reduction modulo the saturated marked span. It must be lowest under the classical reverse operations. By the [subtraction of all vertical strips](../../level34/MARKED.md#removing-all-products), the only such components at these labels are the 45 quadratic products in the quotient. Their leading representatives are independent there. Both operations, multiplication by a quadratic and the quartic variation, raise the homogeneous letter count by two. Indeed $n$ cubic vertices and $2n+1$ edges give a change of $4+3n-2(2n+1)=2-n$ in bare letters. Thus the two quadratic product multiplets already exhaust the possible lowest terms. After removing their lifts no later term of the same homogeneous count can start on another lowest copy.

## Reading the coefficient

At rank three retain the first primitive at level 26, identifying $P_3(v)$ with its polarization $v$. Let $x\in V^*$ be the free scalar triple on the separated plane. The [restriction formula](../README.md#a-coefficient-that-detects-products-at-every-rank) reads, with the same omitted unit on the primitive on both lines,
$$
\begin{aligned}
 P_4(v^3)&\longmapsto v\,x(v)^2,\\
 \delta_{u,\ell}P_4(v^3)&\longmapsto
        2\ell(v)v\,x(v)x(u)^3 .
\end{aligned}
$$
Only the leading comparison is needed. At tree level restriction of the matrix cube is its blockwise cube. The part acting on the interacting block at free degree four acts on a level-22 coefficient, which is marked there. More explicitly compare with the smaller current applied to the corresponding coefficient of the **corrected** restriction. The two agree at order zero, so their difference has zero leading reduction on the surviving graph. On the free block the tree operation preserves the ideal of all jets other than scalars, and differentiates the free degree-two term as displayed. The 45 detected products have independent leading coefficients, so this comparison determines the action in the quotient. It requires no all-order commutation of the quartic current with restriction.

## The only new relation to test

Grade a multiplier of scalar degree $2k$ by $k$. In degree one the product map takes $P_4(v^3)\operatorname{Tr}(X_w^2)$ to $2v\,x(v)^2 x(w)^2$. Its kernel has dimension fifteen. At degree two, before imposing any relation, there are
$$
 10\left(\binom{6+1}{2}+\binom{4+2}{2}\right)=360
$$
columns. Multiply the fifteen relations by each quadratic and act on them by the quartic currents. The currents span the 24-dimensional kernel of contraction $S^3V\otimes V^*\to S^2V$. Indeed a dual vector annihilating $u^3\otimes\ell$ whenever $\ell(u)=0$ gives a cubic vector polynomial parallel to $u$. Its entries are the three coordinates times the same quadratic since the coordinates are relatively prime. The 12 monomials omitting the differentiated variable and the 12 differences with equal contraction used in the code therefore suffice.

[relations.py](relations.py) computes over $\mathbb Q$. The derivative of the primitive is pulled back through any section of the degree-one map. Changing that section changes only multiples of the original relations. The rank is 240. Adjoin all polarizations in $v$ of
$$
 P_4(v^3)\big((\operatorname{Tr}X_v^2)^2-2\operatorname{Tr}X_v^4\big).
$$
The rank increases to 276. These 36 vectors lie in the detector kernel and span a symmetric seventh power. The detector has rank 84, exhausting $276+84=360$. At either end the only possibilities in degree two are therefore 84 or 120. By irreducibility, a single nonzero polarization of the displayed polynomial vanishing in the quotient forces 84. The calculation in the next degree, **conditional on this vanishing**, includes sextics, quartics times quadratics and three quadratics. The generated rank is $1605$ on $1740$ inputs, leaving $135$.

## From degree two to every degree

The degree-two answer is 84 by the [symplectic calculation](README.md) and [orthogonal calculation](orthogonal/README.md). Then every relation visible on one signed triple in that degree holds on the primitive in the quotient. In particular, writing $L_{uv}=\operatorname{Tr}(X_uX_v)$, we have on each primitive component
$$
 L_{uv}L_{wz}=L_{uw}L_{vz},\qquad
 \operatorname{Tr}X_v^4=\frac12 L_{vv}^2.
$$
The first identity permits arbitrary exchanges between pairs in any number of quadratic factors. To increase the trace degree suppose $\operatorname{Tr}X_v^{2k}=2^{1-k} L_{vv}^{k}$ on all primitive components. Polarize one slot to $w$ independent of $v$. Apply the current for $u=v$, $\ell(v)=0$ and $\ell(w)=1$. The term acting on the primitive vanishes by the induction hypothesis because its action is a sum of quadratic multiples of primitives. The rest gives
$$
 \operatorname{Tr}X_v^{2k+2}
 =2^{1-k}L_{vv}^{k-1}\operatorname{Tr}X_v^4
 =2^{-k}L_{vv}^{k+1}
$$
on those components. Thus all scalar products factor through $S^3V\otimes S^{2k}V$.

For clarity take two sets of polynomial variables $x,y$ representing these two symmetric powers and put $\Delta=x_1y_2-x_2y_1$. The detector has precisely the first two Pieri summands, with second rows zero and one. The missing summands have highest polynomials
$$
 x_1\Delta^2 y_1^{2k-2},
 \qquad \Delta^3 y_1^{2k-3}\quad(k\ge2\ \text{for the latter}).
$$
Both already follow from $x_1\Delta^2$ and its flavour lowering $x_2\Delta^2$ at degree one. For the second polynomial use $\Delta=x_1y_2-x_2y_1$ on the remaining linear factor. All required $y$ multipliers have even degree. This proves injectivity into the detector in every degree. In particular the scalar annihilator is the actual kernel of the one-plane evaluation, since its image is a domain and the detected primitive is nonzero.
