# The microscopic chiral variation of a Ward surface

[Registration](REGISTRATION.md) · [Physical states](../su3_primary_20261220/CHANNEL.md) · [Reduction on those states](README.md) · [Independent test](DRESSINGS.md)

The calculation uses one insertion of the marginal density as a mark on the **entire** supercurrent expansion. Its integral gives an invertible operation on the strictly positive instanton coefficients after transfer. This permits the calculation of the sum without truncating the number of fluctuation lines. The cancellation is for matrix elements on cohomology. For example, the long Konishi two-point function has a nonzero charge-one term.

## Physical inputs and chirality

Use the local unitary $SU(3)$ superconformal theory at an ordinary weakly interacting point, its nonanomalous gauge and flat-space superconformal Ward identities, the local action principle on its conformal manifold and the usual sector expansion about the weak cusp. The latter means Laurent series in $g_{\rm YM}$ bounded below at each instanton order, with finite log polynomials at each power. These are physical inputs. No smooth continuation of a space of BPS states away from the perturbative cusp is assumed. We compute the expansion coefficient, with no summability hypothesis.

Use the physical $Q=Q^4_-$ and the Noether normalization of [Chang–Feng–Lin–Tao (CFLT), (2.1) and (D.3)](https://arxiv.org/abs/2306.04673v2). In particular
$$
\{Q^4_-,\Psi_{\beta 4}\}
=-2i F_{-\beta}+\epsilon_{-\beta}[\Phi^{4p},\Phi_{4p}].
$$
On the purely gauge self-dual core this gives $-2iF_{-\beta}$. The barred variation of the dotted gaugino has zero curvature term there. In the [instanton conventions of Alday–Korchemsky, (2.1)–(2.8)](https://arxiv.org/abs/1605.06346v2) this is the branch with $F_{\dot\alpha\dot\beta}=0$, broken **unbarred** Poincaré generators and
$$
\tau=\frac{\theta}{2\pi}+\frac{4\pi i}{g_{\rm YM}^2},\qquad
S_{\rm inst}=\frac{8\pi^2}{g_{\rm YM}^2}-i\theta=-2\pi i\tau .
$$
The core is embedded in three colours. The opposite signs in the two definitions of the connection are accommodated by reversing the sign of the matrix potential. The curvature square, defining trace and chirality are unchanged. The CFLT orthonormal generator basis is retained for all external tensors. No conversion between colour component metrics enters the topological weight.

Mark by $\partial_\tau$ at fixed $\bar\tau$. The local insertion includes the minus sign from differentiating the Euclidean Boltzmann weight. Its gauge part on the core integrates to $+2\pi i$. On a core of the other orientation it integrates to zero. In the perturbative sector
$$
\partial_\tau g_{\rm YM}=\frac{i g_{\rm YM}^3}{16\pi},
\qquad
\partial_\tau\big(g_{\rm YM}^r P(\log g_{\rm YM})\big)
=\frac{i g_{\rm YM}^{r+2}}{16\pi}(rP+P') .
$$
Here $P'$ differentiates the polynomial with respect to its argument. The two-unit increase of the coupling power applies after removing the topological exponent.

For separated points the mark is the chiral exactly marginal top component with its **action** coefficient. Equivalently it is the top of the chiral multiplet for the $\mathcal N=1$ subalgebra with generators $Q^4_\alpha$. This identification and the two supercurrent contact structures are the [marginal insertion and current multiplet identities of Basu–Green–Sethi, (1.4), (2.5), (2.25)–(2.29), (3.32)](https://arxiv.org/abs/hep-th/0406231v3). Only the action variation and the short multiplet are used here. In particular no conjecture on the OPE with a general long field is needed. In gauge-invariant separated matrix elements the mark is killed by $Q$ since it contains both chiral charges acting on the same bottom component. The threefold chiral action vanishes by anticommutation. At coincident points the divergence of the supercurrent and the derivative of its gamma trace in (2.25) must be retained.

One can insert a smooth coefficient multiplying the chiral density. Off shell in chiral coordinates the unbarred action differentiates the two odd coordinates. The variation of the coefficient multiplet with just its scalar component turned on is zero. The top component has zero unbarred variation. A spatial derivative of the coefficient appears in the barred transformation. We use only the first derivative at a **constant** theory. When a local representative differs by a divergence, moving that divergence onto the coefficient gives additional source vertices. For a constant integrated variation they occur at cut surfaces and in contact terms. An equation-of-motion change gives the derivative of the other insertions and the measure Jacobian by change of variables. In particular dropping these terms on the grounds that the classical equations hold on a core would change the regulated prescription.

## A common subtraction

Use position-space normal products throughout, also in the two-point function used to raise a bra index. Compactify by the second stereographic chart at infinity. Fix the vacuum at the conformal origin of the scalar moduli space. The two external fields are at the two poles. Smear the current with minus the gradient of a smooth function equal to one in a ball about the ket and zero outside a larger ball away from the bra. Thus the support of the current is a closed annulus separated from both caps. For an outward-oriented current with positive residue $Q$ this gives the positive charge. The two annuli used to move the charge can have disjoint closures.

The regulator for the *integrated mark* is the following version of point splitting on renormalized correlators. It is useful to specify what is integrated before the distances are sent to zero.

1. Excise caps of coordinate radius $\varepsilon$ at both poles in their own charts. Extend products across the remaining diagonals by Taylor subtraction on test functions. In each normal coordinate of a cluster subtract through scaling degree minus codimension, with a smooth cutoff equal to one near the cluster. Use nested or disjoint subtractions for subdivergences before the outer subtraction. Take the constant part after removing powers and logarithms of $\varepsilon$ at the unit radial scale. Equivalently, add back the subtracted moments as local derivatives of delta functions, discarding divergent parts and keeping the normalization conditions below. Apply this also to insertions with a marked action vertex, to the gauge-fixed vertices and to normal-product counterterms. The charge collision has the specific finite extension in the next section.
2. The fields being integrated are those of the microscopic gauge theory. Take the Fourier coefficient in $\theta$ of these distributions, including the vacuum division. A change to collective coordinates does **not** remove a neighborhood of a pointlike instanton from this prescription. It gives a further cluster, with normal coordinates the size and separations from the centre of vertices collapsing with the core. Use the same Taylor rule there. The size is a length of scaling weight one. Resolve nested scales in increasing cluster size. Angular orientations are compact. Fermionic collective integrals select the full top coefficient, including the lifted modes. At charge one this is degree $24$ in three colours, with $16$ exact modes. The splitting into classical profiles and Wick contractions can redistribute that degree. No separate truncation in profile degree is made.
3. Normalize counterterms to the same flat-space Ward identities, physical $\tau$, charge, normal-product frame and unit vacuum. Use the local gauge identities before reducing by null states. A change to the [previous normal products](../su3_primary_20261220/WARD.md#construction-of-the-physical-operators) is a finite change of the entire operator basis. Keep that change in the endpoint matrices. Curvature contacts at infinity are treated using the inverted insertion, or equivalently the inverted flat chart. Pure background factors divide out with the vacuum.

Here the locality needed in step 2 is the usual Wilsonian locality of the microscopic theory. The reason that a size face is a **spacetime** cluster can also be seen by cutting out a ball about its centre. On a sphere of fixed radius $b$ enclosing a much smaller core, in the gauge regular on the exterior, the gauge field contains the factor
$$
\frac{\rho^2(x-x_0)^\nu}
     {(x-x_0)^2\big((x-x_0)^2+\rho^2\big)}.
$$
Here $x_0$ and $\rho$ are the centre and size. The denominator admits the geometric expansion on that sphere for $\rho<b$. The topological transition is included on the inner patch. The exterior is in the vacuum bundle on the complement of the ball. More generally perform the inner functional integral with arbitrary boundary fields. Sewing on the sphere expands it in the **complete** local-state basis at the centre. This is radial quantization, with the inner topological weight retained. States of dimension $E$ carry the corresponding radial power by dilation, with logarithms on expanding anomalous dimensions. Thus even with lines running out of the cluster, every subtraction is a local insertion against the exterior fields. Taking the full basis avoids any factorization of external matrix elements into classical profiles. Only finitely many powers can diverge at any fixed expansion order. The same sewing with an endpoint or a current inside the ball gives its full normal-product counterterm. The finite integrable part of the ball is included in the uncut correlator.

In particular a bulk pointlike core is **not** set to zero. Without any marked field it renormalizes the vacuum or the microscopic action. With a mark it contributes to the variation of that action. The singlet supersymmetric marginal tangent is fixed by the gauge coupling and vacuum angle. A choice of finite coordinates is fixed by the same chiral variation above. Changes by total derivatives, gauge-exact operators and field redefinitions are retained at the other insertions. This uses the ordinary local action principle for the conformal family, not a Ward identity for a cut integral on the smooth part of an instanton moduli space.

## Size, centre and spatial faces

For clarity the single-core compactification can be written in the two flat charts. In unit inversion the transformed centre and size, up to an orthogonal change of frame, are
$$
x'_0=\frac{x_0}{x_0^2+\rho^2},\qquad
\rho'=\frac{\rho}{x_0^2+\rho^2},\qquad
\frac{d^4x'_0\,d\rho'}{(\rho')^5}
=\frac{d^4x_0\,d\rho}{\rho^5}
$$
in absolute density. Use an orientation-preserving transition by composing inversion with a reflection. These relations follow by transforming the core density $\rho^4/((x-x_0)^2+\rho^2)^4$. Use
$$
\frac{2\rho}{1+x_0^2+\rho^2}
$$
as the size defining function in the compactification. It is unchanged on overlap, has simple zero at the finite small-size boundary and treats the large-size region as a small core at the second pole. Indeed $\rho'\le 1/\rho$ and, for $x_0\ne0$, $\rho'\le 1/(2|x_0|)$. Along either unbounded end $|x'_0|$ also tends to zero. This covers the joint corner, including centres escaping at a rate different from the size. Use a partition of unity on the two charts. Derivatives of its two members add to zero. There is no second, independent surface removed at infinity. The current smearing has compact support. The marginal integral at spatial infinity is the bra cap of step 1.

Here is a useful way of tracking face terms when differentiating. Keep the gauge matrix potential unscaled, use coupling-independent collective constraints, and put the cutoff on these geometric coordinates. Then $\partial_\tau$ differentiates no face. If a coordinate change with velocity $v$ is used instead, denote the full integrand density by $w$ and the cutoff by $\chi$. The extra terms at finite cutoff are
$$
\int \big(\chi\,\operatorname{div}(wv)+w\,v(\chi)\big)=\int\operatorname{div}(\chi wv)=0 .
$$
The normal derivative of $\chi$ is essential. This is change of variables including the displaced boundary, for compactly supported regulated integrals. Use the graded divergence for odd variables. The same equality holds for every subtracted moment and hence for its finite part. This handles changes of zero-mode frames, gauge slice and moving collective origins. Physical changes of weights in fixed coordinates remain in the mark. For example, the finite part of the moment of $r^{m-1}(\log r)^h$ on $0<r<1$ is $(-1)^h h!/m^{h+1}$ for $m\ne0$, and zero for $m=0$. This follows by differentiating $(1-\varepsilon^m)/m$ in $m$ before taking the finite part, with the continuous extension at zero. Hence the finite part of the integrated derivative of $r^m(\log r)^h$ is $\mathbf 1_{h=0}-\mathbf 1_{m=h=0}$. A constant lower face is retained. In particular the $2\pi i$ from the action has no opposite displacement term.

The current calculation below uses a spacetime Ward surface on the **whole** subtracted theory. It never drops an integral of a supervariation over a truncated moduli domain. For a local field variation one must distinguish a coordinate change from a true Ward insertion with a fixed cutoff. In the latter the derivative on the cutoff is a face insertion. At a size face the sewing argument above places it in the bulk action, current, or one of the two endpoint clusters. At separated points the restored Ward identity fixes the sum with the action and measure variations. At a coincidence the following local calculation determines what survives. This distinction is needed even when the smooth-core integrand is a total derivative.

## Complete current mark

Let $J^\mu$ be the component of the microscopic supercurrent for $Q$, including the charge-preserving improvements. It is obtained by varying the full gauge-fixed action with parameter multiplied by a test function and collecting derivatives of that function, integrating higher derivatives by parts. Use the CFLT action (D.9) with the instanton weight above. For example, with the odd parameter factored to the left, the local change $\delta_f$ for a test function $f$ acts by
$$
\begin{aligned}
\delta_f\Phi_{np}&=2f\delta^4_{[n}\Psi_{p]-},&
\delta_f A_{\beta\dot\gamma}&=-f\epsilon_{-\beta}\overline\Psi^4_{\dot\gamma},\\
\delta_f\overline\Psi^n_{\dot\beta}&=2ifD_{-\dot\beta}\Phi^{4n},&
\delta_f\Psi_{\beta n}&=f\big(-2i\delta^4_n F_{-\beta}
+\epsilon_{-\beta}[\Phi^{4p},\Phi_{np}]\big) .
\end{aligned}
$$
The regulated insertion to the left of an ordered product is obtained by applying
$$
\delta_f S-\delta_f\log d\mu
$$
to its weight, including the cutoff in the density before differentiating. For a cutoff with zeros use the variation of the density itself. The positive sign is fixed by changing variables in the full integral. The result on a product with $f=1$ near the first field and zero near the others is the variation of that first field, including its subtractions. Any fermionic fields passed when placing the charge give their usual graded signs. For a first-derivative Lagrangian the coefficient of the derivative of $f$ in the action is the sum of the canonical momenta times the elementary variations minus the surface term in the constant variation. The outward current sign is fixed by the linking identity. In this prescription a covariant derivative varies both its connection and the differentiated field. For a higher derivative term the derivative product rule on every derivative gives the same prescription. Gauge-fixing and ghost insertions are included by varying the gauge-fixing functional and its gauge differential. On separated gauge-invariant operators a gauge-exact insertion has zero matrix element by the gauge Ward identity. Its contacts are treated before this reduction. Integrating out auxiliary fields entails their local contractions.

To specify the sum, write $W$ for the product of the two normal products and the smeared current, $S$ for the full Euclidean action and $d\mu$ for the remaining measure. In this subsection $\langle\ \rangle$ includes every topological sector before coefficient extraction. Direct differentiation gives
$$
\partial_\tau\langle W\rangle
=\langle \partial_\tau W\rangle
+\langle W(-\partial_\tau S+\partial_\tau\log d\mu)\rangle
-\langle W\rangle\langle-\partial_\tau S+\partial_\tau\log d\mu\rangle .
$$
The logarithmic measure notation means differentiation of the density before Grassmann integration. Equivalently use the original field measure and differentiate the change of variables, without taking a logarithm of a Grassmann integral. In a fluctuation expansion this formula has the following exact terms.

| Part of an arbitrary graph | Terms of its derivative |
|---|---|
| Exponential and vertices | $+2\pi i$ times the charge-one term. Replace each remaining vertex by its derivative once. For $n$ identical vertices the factor $n/n!$ is $1/(n-1)!$. |
| Propagators | For quadratic operator $K$ on nonzero modes replace each line by $-K^{-1}(\partial_\tau K)K^{-1}$. Retain the derivatives of the inclusion and restriction of that space at its two ends. |
| Gaussian integral | For a factor $(\det{}' K)^b$ insert $b\,\operatorname{Tr}'(K^{-1}\partial_\tau K)$ in a fixed frame. This includes ghosts and the signed statistics factors. |
| Collective integration | Differentiate Jacobian, constraints, lifted-mode action and gauge determinant. For varying frames combine the frame derivatives with the Jacobian and face formula above. |
| Current | Differentiate the full Noether vertex, including coincident contractions, regulator and contact vertices. No bound is put on the number of its legs attached directly or through action vertices to either normal product. |
| External fields | Differentiate all covariant jets, endpoint normal products, conversion matrices, inversion and radial conjugation. Keep both external indices free. |
| Subtractions | Differentiate each local term of each forest, including source derivatives and the finite Ward restorations. The last term in the formula divides out all vacuum components. |

For instance the line and determinant terms are exactly the derivative of the normalized Gaussian functional with arbitrary sources, by differentiating $KK^{-1}=1$ and the determinant. Differentiating its arbitrary source derivatives proves the enumeration for coincident legs as well. It includes lines returning to the current and seagulls. Repeating on every interaction monomial proves the formula with arbitrary valence and loop number. The table describes alternative coordinates for differentiating the same integral. A determinant already represented by ghost lines must be counted only once.

### Collision of the mark with the current

Write $x$ for the mark and $y$ for the current point. Consider the distribution of their product away from the endpoint caps. For distinct points it is conserved in $y$. On an arbitrarily small sphere linking $x$ its charge residue is zero by the separated chiral action. In particular this statement holds inside arbitrary spectator correlators. It concerns the local operator at $x$, with no assumption on its charge contacts with coincident spectators.

Take any local extension of this product across $y=x$. Its divergence there is a finite linear combination of derivatives of $\delta^4(y-x)$ with operator coefficients at $x$. The coefficient without derivatives is the linking residue just computed. It is zero. Every term with positive derivative order can be removed by a contact on the current. In fact, for multi-index $I$ of order $n>0$ and operator coefficient $B_I(x)$ add the vector distribution with component $\mu$
$$
-\frac{I_\mu}{n}\,\partial_y^{I-e_\mu}\delta^4(y-x)B_I(x)
$$
when $I_\mu>0$, and zero otherwise. Here $e_\mu$ is the unit multi-index of that derivative. Taking its divergence gives the negative of the original term since the four multiplicities total $n$. This is the polarized symmetric derivative prescription. It is covariant. It includes the derivative Ward terms from the short multiplet, so setting the gamma trace to zero inside a coincident product is unnecessary. The resulting extension is conserved throughout the annulus. Its flux at fixed $x$ can be computed on **either** side of $x$, with no intersecting fields. This also proves the statement with smooth sources without ever interchanging two singular integrals.

All differences from the actual derivative of the current integral now consist of the following local terms.

* The two caps give linear maps on the bra and ket normal products. Derivatives of a contact act on the full test function or on a local descendant. Both are included. Their coefficients are the same in a two-point function with no current, since the annulus is disjoint from both caps.
* At the current, integrate the difference of extensions over the mark at constant coupling. Add the explicit current derivative, the derivative of its subtraction and any current-sized cluster at a size face. This gives **one local current**. It is conserved off other fields. To see this, take its divergence in an arbitrary smaller annulus. The full differentiated correlation is conserved there by differentiating ordinary current conservation. The constructed extension is conserved there, as are the endpoint terms. This argument on all test functions fixes a local conservation identity, stronger than independence of a single sphere radius.

In a homogeneous subtraction the remaining current has engineering dimension $7/2$, the original chirality and the same internal representation. Its charge is a scalar times $Q$. Here one uses the ordinary simple interacting $\mathcal N=4$ theory, with one stress tensor multiplet and no free gauge-singlet factor. A spin-$(1,1/2)$ primary conserved at this dimension would give a supersymmetry current. The four internal components of the unique current are already the four supersymmetries, and the singlet variation cannot rotate their internal index. A gamma-trace primary alone could be conserved only at the free spinor bound. For a derivative of a dimension-$5/2$ spinor the two vector-spinor structures are the gradient and the antisymmetric improvement. Conservation eliminates the gradient since the spinor has no Laplace null. A gauge-singlet dimension-$3/2$ spinor for further derivatives is absent. The same reasoning in the physical dilation eigenbasis excludes long admixtures with a nonzero charge. Improvements have zero flux by Stokes on the closed three-sphere. In particular the enlarged free higher-spin symmetry cannot be used at this step. The [supercurrent bundle argument](https://arxiv.org/abs/2112.11425v2) in sections 2.3 and 2.6 explains the corresponding finite connection ambiguity.

### Evaluating the sum

Use full column bases of normal products at the two charges. Let $G$ be the output two-point matrix, $M$ the current three-point matrix and $Q$ the physical action in these bases, so $M=GQ$. Denote the two ket variations by $A_{\rm in},A_{\rm out}$ and the bra variation by $B$. They include **all** endpoint terms above. Write $c$ for the coefficient of the remaining local charge, and $U$ for the subtracted bulk variation of the output form, with the vacuum subtraction. Use the conserved extension to move the current inside the mark. At every separated $x$ the inner flux acts on the ket first. The entire bulk term is therefore $UQ$. In particular this step does not assume there are no current-connected fluctuation graphs. It evaluates their full marked sum by the linking integral.

$$
\begin{aligned}
\partial_\tau M&= B M+M A_{\rm in}+UQ+cM,\\
\partial_\tau G&= B G+G A_{\rm out}+U,\\
\partial_\tau Q
 &=G^{-1}\big(\partial_\tau M-(\partial_\tau G)Q\big)\\
 &= Q A_{\rm in}-A_{\rm out}Q+cQ .
\end{aligned}
$$

The first cancellation removes the bra and the bulk terms **including their instanton coefficients**. A different current extension changes only local terms already included. The same subtraction of $U$ in both equations is crucial. As a check on the order of multiplication, the cap of the bra cancels on the left, and the cap of the output ket enters with a minus sign on the left of $Q$.

At perturbative order the entries of $A$ and $c$ can be taken in $g_{\rm YM}^2$ times power series in $g_{\rm YM}$ in canonical fields. The separated action mark starts with two canonical fields and the factor $g_{\rm YM}^2$. Homogeneous subtractions in a fixed word frame act on the expansion coefficient by coefficient, without dividing by anomalous dimensions. Canonical rescaling of a word contributes its signed field count times $i g_{\rm YM}^2/(16\pi)$. Currents and their tree normalizations have regular canonical expansions. The same bound on $c$ follows by applying the final equation to the nonzero free transformation of a member of the stress tensor multiplet. This bound need not hold in a singular basis diagonalizing an exponentially small splitting. No such basis is used.

Thus all graph and face terms reduce to local matrices in a **homogeneous** equation. Their individual finite entries are scheme dependent. [The transfer](README.md#the-charge-one-equation) evaluates their contribution to the requested physical matrix for arbitrary such entries.
