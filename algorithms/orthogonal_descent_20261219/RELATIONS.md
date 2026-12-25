# Earlier images and finite relations in a terminal weight

Use the same trace convention, relative jets and formal comparison hypotheses as in [the all-order identity](RESOLVENT.md). Fix a pure target $S^p$. Grade $r$ has dotted-first weight $(p-r,p-r;r,r,r)$ and terminal length $2p+r$. Its incoming correction space has one fewer letter. It contains **exactly one** second jet. Only $Q_0,Q_1$ can act on it. All first-jet words are closed. Work throughout in colour-reflection-even invariants. Pairs of epsilons reduce to metric contractions, and the odd sector cannot map into the pure target.

## Passing to stable equations

At each grade, take all stable trace words modulo cyclicity and skew transpose. First quotient by the equations of one-second-jet words, with the $\hbar$ factor on $Q_1$. The resulting filtered vector space has the ordered classical trace monomials as a free basis over the formal parameter. To see spanning, exchange adjacent scalars by the [cut identities](RESOLVENT.md). A correction removes one of each scalar. All other exchanges are exact with no correction. Termination follows from scalar count and ordinary sorting. One may take the symmetric average within each trace as the section. The swap differences and this average determine the value of every word.

Here is the independence argument, specifying the hypothesis used. At fixed weights and order the reduction has polynomial coefficients in the empty trace $N$. Specialize at arbitrarily large even $N$. There are no additional cochain identities at these lengths. The classical ordered quotient injects on Cartan by assigning a separate plane to each factor and descending in the number of occupied planes. Thus every incoming differential to a terminal grade vanishes by the [pagewise Cartan-image theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md), under its original quantum product and comparison hypotheses. All intermediate terminal grades in this argument have injective restriction as well. A dependence beginning at any positive power of $\hbar$ would give an incoming differential by taking the first nonzero ordered coefficient in a primitive equation. Equivalently reduce every individual equation by the chosen algorithm. Each coefficient vanishes at all sufficiently large even $N$, so is identically zero as a polynomial. This proves independence at every formal empty-trace value, **before** imposing the additional finite identities. No injection on the physical Cartan is assumed.

Write $I_r$ for the entire stable space of first-jet identities at defining dimension $N$ and $J_r$ for that of one-second-jet identities. Finite invariant cochains lift by the orthogonal first fundamental theorem. Thus an incoming hit by order $R$ is equivalent to expressing $\hbar^R S^p$ as a sum of the stable residues of $\hbar^{R-r} I_r$ for $0\le r\le R$. Indeed lifting a finite primitive gives precisely such errors, and conversely the errors vanish on specialization. An identity of the form $Q_0J_r$ can be discarded if the next lower grade is retained, since its residue is $-\hbar Q_1J_r\subset\hbar I_{r-1}$. This handles every homogeneous correction, without any particular choice of a primitive.

## Which Taylor components are needed

The [two reverse and forward Ward identities](../n4_d2_20261219/WARD.md) give the full Taylor action on each page. In the dotted-first order the pure highest weight has two rows of length $p$. A grade $r$ highest vector mapping to it has diagram $(p-r,p-r,3^r)$. In particular $r\le p-3$ for a positive incoming order. For this selection, take the cohomology of the classical differential first. The action on each successive associated grade is the ordinary Taylor action, since the correction to a reverse operation raises order. The leading action on tensor powers decomposes into covariant Schur modules. Each page is an invariant subquotient of these. The weight displacement through the differential is constant and adds $r$ to both dotted weights and subtracts $r$ from each flavour weight. Intertwining each elementary raising and lowering operation therefore carries the highest weight to the highest weight with this displacement whenever the map on the simple summand is nonzero. A pure target has no flavour entries, so the first two rows of that source must each accommodate the three columns below them. This gives the separate cutoffs $10-3=7$, $13-3=10$ and $14-3=11$ for the three named targets. We give the cochain-level version of the reduction, since simply selecting a weight space would be insufficient.

Use three scalar variables $x_i$ as path labels and $L,M$ as the two odd labels. The six forward operations replace one scalar by a gaugino. Their ordered product extracts the six odd parameters in a simultaneous translation $x_i\mapsto x_i+\eta_i L+\xi_i M$. The six reverse operations have the two-input corrections of the Ward identity. On the pure right-hand side its contributions vanish after the six forward operations.

Let $m=p-r-3$. Use all flavour and dotted singlets at weight $(m,m;r+2,r+2,r+2)$ before the six forward operations. The full product of the six reverse operations followed by all six forward operations acts by a nonzero scalar on the pure line. One direct check uses the Taylor module of its two rows. In a rectangular superminor with two even rows and $p$ columns, move three pairs of boxes into the three odd directions. The coefficient can also be obtained by the following calculation. Use the tensor power of $p$ copies of the exterior square of the natural Taylor space. Its unique all-dotted extremal vector generates the two-row module. In the action of a reverse translation followed by a forward translation, let $U$ be the two-by-three matrix of independent odd forward parameters and $V$ the three-by-two reverse matrix. The coefficient returning to that vector is $\det(1+UV)^p$. The identity
$$
 \det(1+UV)^p=\det(1+VU)^{-p}
$$
uses the sign from cyclically rotating one odd entry in each trace power. More directly, taking the six reverse operators on the highest vector and their adjoints in reverse order gives a nonzero squared norm. Give all natural tensor slots their positive orthonormal basis and use the graded tensor rule. The adjoint of each single replacement is the reverse replacement. In the sixfold reverse product the component that converts both dotted slots of copy $j$ into odd species $j$ for $j=1,2,3$, leaving every other copy unchanged, is nonzero. Each such conversion turns an exterior pair of even vectors into the nonzero graded exterior square of an odd vector. No other assignment contributes to that component. The product returns to a one-dimensional highest weight, proving the scalar is nonzero for $p\ge3$. This argument uses the Taylor slots, independently of the finite colour realization.

Apply this composition to a putative primitive of $\hbar^R S^p$ before lifting to stable words. On first-jet terminal inputs a nonzero two-input reverse correction must consume both complementary flavours and then outputs a single gaugino. Its contraction in a general trace need not vanish. In the composition on the pure target it can only contribute **after** earlier reverse replacements. Each such use raises the quantum order, decreases length by one and leaves a negative final flavour count after the six forward replacements. Thus only the classical reverse product contributes on the pure target. At intermediate grades the corrected reverse action is retained. It preserves the excess of Taylor degree over length. Lift the primitive after the reverse product and average in the scalar and dotted singlets there. Both exterior volumes transform trivially under these two special linear groups. Apply the strict forward product to the lifted equations. All finite errors are consequently in the stated sixfold image, and the right-hand side is a nonzero multiple of $\hbar^R S^p$. This proves sufficiency for exclusion. The construction is compatible with $Q_0J_r$ and the lower-grade replacement above by the strict forward identity.

## The path filtration

Use the [complete orthogonal determinant presentation](../structural_reduction_20261204/SFT_STRAIGHTENING.md). A determinant of size $D\ge N+1$ gives $D$ open paths with ordinary edges and any closed components. Work in $I_r/Q_0J_r$, in decreasing order of $D$, always retaining the span at larger sizes. Graded exchanges **inside** each open path or closed component are allowed here by inserting the corresponding second jet in the very same relation. This does not order a trace across determinant endpoints. In particular an open path contains at most one of each gaugino. The maximum possible path count is $p+2r+3$, by the [whole-weight bound](../higher_lifts_20261211/ORDERED_RELATION_PROOF.md). Label its deficiency by
$$
 e=p+2r+3-D,\qquad 0\le e\le p+2r+2-N.
$$

After polarization the path presentation is generated by coefficients of the normalized Pfaffian $P(1+A)$ with a self-adjoint pencil $A=d\,1_2+U$ in the convention of [the congruence calculation](FREEDOM.md). The entries here are formal supercommuting paths, before the final Pfaffian assembles traces. The scalar part $d$ contains positive even lengths, and $U$ is traceless with odd lengths. To see completeness, colour each end with one of the two column labels. The endpoint directions on an oriented path of length $k$ are
$$
 e_i e_j^{\mathsf T}+(-1)^{k+1} e_j e_i^{\mathsf T}
$$
times the path monomial, in the alternating-form convention before raising one auxiliary index. One takes the two-column alternating coefficient. In its Pfaffian expansion the two endpoint lists each occur with their alternating signs, giving the determinant of the endpoint pairings by the Leibniz formula. Equivalently, polarize each path with its own coefficient and antisymmetrize the $2D$ auxiliary-colour slots. The auxiliary determinant representation occurs on shape $(D,D)$, whose transposed shape is the endpoint minor $(2^D)$. Varying the endpoint directions exhausts its coefficients. The signs on reversing paths are the endpoint sign, $k$ skew transposes and the Koszul sign for the path monomial. This is the [same polarization](../orthogonal_multiplicity_20261212/CONGRUENCE.md) with the graded permutation of the labelled slots. This spanning argument only requires the second fundamental theorem. It makes no assertion that the coefficients are independent.

For any positive path matrix $Y$, the infinitesimal congruence gives
$$
 \delta A=Y^\dagger A+A Y+Y^\dagger+Y,\qquad
 \delta P=\operatorname{Tr}_{2N}(Y)P .
$$
In homogeneous degree $D$ in the pencil variables the constant part of $\delta A$ uses degree $D+1$ of the Pfaffian. Hence scalar $Y$ eliminates closed components in favour of path variations and larger sizes. For traceless $Y$ the remaining equation is invariance under $\delta A=Y^\dagger A+A Y$. The congruence holds before path sorting. Its use on path monomials is justified by the preceding exchanges modulo $Q_0J_r$.

## Bounding the entire quotient from above

Take any linear functional on this grade of the filtration after the six replacements. Apply it to the pencil coefficients at the preceding singlet weight, including the six replacements. The resulting homogeneous polynomial $F(A)$ is invariant under the positive traceless variations, constant auxiliary conjugation and translations of $x$ by $L,M$. The last statement follows because the product already contains all six odd replacements. The scalar character before the replacements is $\det^{r+2}$.

Identify traceless auxiliary matrices with three-vectors by the Pauli basis of [the trace calculation](RESOLVENT.md). Its form is $\operatorname{tr}_2(U^2)/2$. Write the scalar-linear part as $X^{\mathsf T}x$. Where $X$ is invertible choose scalar coordinates making it the identity and translate away both gaugino-linear vectors. In these coordinates the complete remaining data needed to determine $F$ are

* the coefficient $t$ of $LM$ in $d_2$, the degree-two part of $d$,
* the parts of $W=\operatorname{tr}_2(U^2)/2-d^2$ of even lengths at least four.

To check this assertion, use ascending path length. A traceless odd-length variation has the anticommutator with $A$, so at its next degree changes $d$ by twice its scalar product with $x$. This removes every term containing a scalar in $d$, leaving only $tLM$. Higher changes are deferred. An even-length traceless variation acts by a commutator on $U$. At each remaining odd length the difference of two choices for $U$ with the same $W$ is orthogonal to $x$. Such a vector is an antisymmetric matrix times $x$, hence is removed by this commutator. Explicitly for a homogeneous vector $f$ of scalar degree $j$ with $x\cdot f=0$, multiplication of $\partial_i f_k-\partial_k f_i$ by $x_i$ and summation gives $(j+1)f_k$. This works coefficientwise in the two exterior variables. Conversely the higher $W$ terms are free on this chart, since each contains a scalar and the radial component is solved by the same Euler identity. Only rational numerical divisors are used in these steps.

A component of $W$ has $n$ scalar slots, $g=0,1,2$ gauginos and $n+g$ even, at least four. A product has $2b$ gauginos. Restoring the scalar coordinates shows that $F$ is a sum of
$$
 (\det X)^{r+2} t^{m-b}
 \ \text{invariant contractions of the normalized higher components of } W .
$$
The normalized components use the inverse coordinate change and the translations just described. Counting markers gives
$$
 b\le m,\qquad
 e=\sum_{\substack{\text{higher components}\\\text{in the product}}}
      (n+g/2-2).
$$
In fact $W$ uses two paths, $t$ one, and normalization of a component uses $n$ inverse scalar slots. Scalar contractions use the three-dimensional orthogonal form. The total number of scalar slots is even, so two orientation tensors can always be replaced by pairings. Dotted doublets use the alternating pairing. Odd components obey the exterior sign.

### Regularity test

A polynomial cannot acquire negative powers on the following slice. Take $X=\operatorname{diag}(h,1,1)$ and write the linear combination in the first direction as $h x_1+\alpha L+\beta M$ with odd markers. Set the other free single markers to zero. In the two-dimensional transverse directions the columns are already normalized. In the first direction substitute
$$
 x_1\longmapsto (x_1-\alpha L-\beta M)/h .
$$
Before substitution allow arbitrary $d_2$ along that axis and arbitrary cubic first component on the axis. The quartic $W$ there is
$$
 (h x_1+\alpha L+\beta M) f_3-d_2^2
$$
with $f_3$ twice that cubic. The coefficient $t$ uses $d_2$ **after** substitution. The other quartic coefficients and all even lengths above four may be varied freely. For the latter statement work where the $x_1^2$ coefficient of $d_2$ is nonzero. Along the axis, multiplication by $d_2$ solves for the next even part of $d$ since the leading $x_1^2$ is invertible in the homogeneous division with the two exterior variables. At each length at least six the quotient is still polynomial. Off-axis coefficients are solved by the two transverse linear components of $U$. These choices require no negative powers of $h$.

[The upper-bound replay](poles.py) creates the products and the invariant contraction graphs, including loops and their multiplicities. Its independent character count extracts scalar partitions with all rows even by the three-variable Weyl denominator and dotted singlets by weight zero minus weight two. The contraction basis attains that count modulo 1000003. The code keeps every coefficient of negative powers of $h$ on the displayed slice, including the odd translation parameters and signs. Its rank modulo this prime is a lower bound over the rationals, hence subtracting this rank gives an upper bound on the entire relation quotient. No modular vanishing assertion is needed.

## Independent ordered lower bound at even grades

Use arbitrarily many independent signed Cartan planes for the stable ordered trace words. The empty trace remains the formal constant $N$. For a nonempty even supermonomial label $w$ write $Y(w)$ for a slot in the basis of assignments to distinct planes. With the usual divided multiplicities the product of plane factors $1+f$ has coefficient generating series $\exp Y(f)$. This is an invertible linear change of basis by the maximal number of occupied planes. In a normalized Pfaffian the plane factor at the spectral variable $v$ is
$$
 1+2d/v-W/v^2 .
$$
Consequently a polynomial of degree $k$ in the plane labels gives on the pencil the same polarized polynomial evaluated on $2vd-W$ with prefactor $v^{-2k}$. These evaluations are legitimate linear tests on stable ordered expressions. A zero of order $j$ in the polynomial at $v=0$ annihilates every size larger than $2k-j$. This is on pencils without closed spectators. The scalar congruence removes such spectators without decreasing the size, so the same vanishing holds on the full larger-size span.

We detail the count using ordinary scalar slots before the native graded substitution. At total length $2p+r$, the required ordinary partition is the transpose of the Taylor partition,
$$
 \Lambda=((r+2)^3,2^m).
$$
Indeed the elementary physical letters are parity-shifted Taylor slots. Polarizing their labels twists the permutation action by sign. The same multiplicity spaces may be tested on ordinary commuting labels with at least $m+3$ independent variables. After the graded substitution the partition is present, and its extremal weights are related by the six replacements proved above. All maps here are equivariant on polarized slots. A nonzero multiplicity minor on this partition is preserved by that substitution, by the symmetric-group decomposition in characteristic zero.

Take higher label lengths $\ell$ from a product in the preceding count, $\ell_i=n_i+g_i$. Keep $b$ as there. Write $j=m-b$. The remaining labels of length two form the symmetric algebra of a symmetric quadratic form. Its degree $k_2$ is fixed by
$$
 2k_2=3(r+2)+2m-\sum_{\substack{i\\\mathrm{higher\ labels}}}\ell_i .
$$
The usual symmetric-matrix decomposition contains each partition $2\mu$ of $2k_2$ with even rows once. For clarity, the highest vector is the product of leading principal minors to successive differences of the parts of $\mu$. On the dense triangular factorization of a symmetric matrix, unipotent invariance leaves only the diagonal factors. Polynomiality requires these successive differences to be nonnegative. This proves the multiplicity assertion directly.

Take precisely those $2\mu$ with $j$ rows below the first three and those rows of size two. On the pencil the quadratic form is a Gram matrix of rank at most three plus $2vd_2$. Each minor of size $i>3$ vanishes to order at least $i-3$. The highest vector therefore vanishes to order at least $j$, and at exactly $j$ on a diagonal Gram matrix with generic complementary quadratic form. This leading map is injective on the whole irreducible representation by equivariance. Different representations have independent images. The higher components $W_\ell$ can be freely varied over the generic three-scalar chart in the graded setting, as shown above.

In the ordinary polarization with additional scalar directions one only needs tensors with at most two copies of each additional direction. For precision about the leading-rank argument, the following graded formulation avoids any assumption of freedom of an ordinary quartic on a larger null space. Restrict the quadratic-form leading maps to the superspace with three even and two odd labels. Their multiplicity-one components are still nonzero there. For example take the minor tensor alternating on the first three ordinary slots and $j$ further slots in each column. Assign the extra slots in one column to $L$ and those in the other to $M$. The graded alternation on repeated odd slots is symmetric, and gives a nonzero multiple of $t^j$ times the leading three-direction Gram determinant. The remaining minors of size at most three are tested on the three ordinary slots. This is exactly the leading highest coefficient for the corresponding super Schur module. Equivalently the ordinary computation tests a multiplicity map between polarized tensor functors, and every diagram inside $\Lambda$ survives on the three-even two-odd superspace. On that superspace the higher $W_\ell$ are independent as superpolynomial variables over the linear and quadratic coefficients on the full-rank chart. The only generally constrained higher coefficients would be paths with no scalar slots, and these vanish with just two exterior variables. Thus tensoring the leading quadratic map with the higher components preserves the stated independence.

With $k=k_2+\#\ell$ we have $2k-j=D$. The multiplicity of $\Lambda$ in the product of these quadratic modules with all higher symmetric powers gives the ordered lower bound at **exactly** size $D$. The tests kill larger sizes, so the bounds add over the filtration. [The independent count](cartan_rank.py) takes the character inner product with the skew shape $\Lambda/(2\mu)$ by removing rim hooks. For $a$ identical labels of length $\ell_i$ it forms the cycle expansion of $h_a[h_{\ell_i}]$, the character of the $a$th symmetric power of the $\ell_i$th symmetric power. In a cycle of size $s$ the inner cycle lengths are multiplied by $s$. Each partition with $m_i$ parts equal to $i$ has coefficient the reciprocal of the product of $i^{m_i}m_i!$. The computation uses exact rational arithmetic. Equality with the upper bound proves that ordering is injective on the actual quotient, including all dependencies of determinant presentations.
