# Proposal: quantum fortuity from the actual protected product

Date: 2026-12-04, Asia/Shanghai.

**Status:** a proposed quantum extension of the classical product-based classification. Equivalence to fortuity defined by a quantum rank covering is not proved. This document supplies mathematical definitions and conditional implications; it supplies neither a new SO/Sp census nor a new research-score claim. The relevant open programme gates are L-F05 and L-F06.

**Completion follow-up:** [the complete freedom and fixing study](../quantum_completion_freedom_20261204/README.md) distinguishes a specified quantum class from its classical label. It proves that the j24 lower class has exactly 129 independent completion parameters in the declared native homogeneous highest-weight sector, and that all 129 directions are actual protected products. Its generic quantum-monotone verdict is therefore independent of that entire completion fibre. This does not assert completion-independent classification for arbitrary classical classes or unrestricted physical finite renormalizations.

## 1. Conventions and fixed input

Use the manuscript's differential $Q_0$, loop terms $Q_r$, full differential $\mathbf Q$, formal parameter $\hbar$, and marked product $\star$, with their existing normalizations. Brackets mean cohomology for the differential shown. A regular expression has nonnegative powers of $\hbar$; a Laurent expression allows finitely many negative powers. An $\hbar$-torsion cohomology class is annihilated by some positive power of $\hbar$.

Use the native coefficient field: $\mathbb Q((\hbar))$ for the archived rational matrices, or the manuscript's $\mathbb C((\hbar))$ when working with its complex coefficients. Retain any constants already present. This choice changes no operator normalization.

The following input must be fixed before classifying an operator:

1. The quantum theory, the chosen supercharge, and the complete quantum cochain complex, including every finite-colour identity and allowed incoming sector.
2. Its actual quantum product, including the prescribed contact terms. A solution of a closure equation alone is not a definition of the product.
3. The full intrinsic protected half-BPS multiplet space, with all components and compatible descendants that represent cohomology of the chosen supercharge. In the formal trace implementation, one must establish its identification with the chosen completed graviton generators.

“Full” prevents a choice of single-trace basis from becoming part of the definition. It does not mean adjoining arbitrary BPS operators, arbitrary higher-order completions with the same classical term, or all possible OPE coefficients of all operators. The half-BPS representation condition fixes the generating space independently of the desired SO/Sp answer. The collection of full half-BPS multiplets is not itself asserted to be a subalgebra; its products generate one.

An intrinsic physical half-BPS subspace and a list of formal representatives are different inputs until their comparison is proved. Where only the latter is available, the conclusion is explicitly relative to that formal protected-generator subspace.

## 2. Definition and precisely what is unique

In generic formal quantum cohomology, take the linear span of the identity and **all iterated actual quantum products** of these protected generators. This is the proposed **quantum monotone subalgebra**. The proposed **quantum fortuitous space** is the vector-space quotient of full generic quantum cohomology by that subalgebra.

For a nonzero actual quantum class, its membership in the monotone subalgebra is a unique yes-or-no question. Equivalently, its coset in the fortuitous quotient either vanishes or does not vanish. A zero generic class, including any regular class killed by a power of $\hbar$, is reported as zero before this classification.

This gives a canonical membership label after all input is fixed. It does **not** give a canonical decomposition of an arbitrary vector into a monotone vector and a pure fortuitous vector. A vector with both components has a nonzero quotient coset. The set of all vectors with nonzero coset is not a vector subspace: two such vectors can sum to a monotone vector. The dimension of the quotient counts independent directions modulo monotones, not the number of nonmonotone vectors in an arbitrary basis.

The quotient is naturally a module over the monotone subalgebra. It is generally not an algebra or a module over the full quantum ring. A proper subalgebra containing the unit cannot be an ideal of that ring, since any ideal containing the unit is the whole ring.

At a physical coupling, a specified positive two-point inner product would select an orthogonal complement and identify it with the quotient. A formal Laurent coefficient field does not itself provide that positive inner product. The original rank-covering definition uses the physical orthogonal complement; replacing it by a quotient preserves the corresponding abstract vector space, but not an unprovided choice of representative. See Chang–Lin, *Holographic covering and the fortuity of black holes*, Definition 4, equations (2.6)–(2.8): <https://arxiv.org/html/2402.10129v3>.

## 3. Localization and the correct saturation

First form regular quantum cohomology, then quotient by its $\hbar$-torsion. The resulting module embeds into generic Laurent cohomology. Inside this torsion-free regular module, the regular version of the monotone space is

\[
\text{torsion-free regular quantum cohomology}
\quad\cap\quad
\text{generic quantum monotone subalgebra}.
\]

Equivalently, a regular class has monotone generic image exactly when some nonnegative power of $\hbar$ times that class belongs to the regular product-generated image. This is saturation of the **actual quantum product image**. It is not saturation of the classical product span in $H(Q_0)$.

For clarity, this condition can be tested even before removing torsion:

\[
\exists r\geq0:\quad
\hbar^r[\mathcal O]_{\mathbf Q}
\in\text{regular quantum product image}.
\]

Indeed, equality after removing torsion means that the difference is killed by another finite power of $\hbar$. Multiplying by that power gives the displayed equality in regular cohomology. Conversely, the displayed equality immediately gives membership after localization. Torsion classes satisfy this condition because a power of $\hbar$ sends them to zero, but their generic images are zero and therefore are not counted as monotone states.

The saturation is a subalgebra: if multiplying each of two classes by a power of $\hbar$ puts it in the regular product image, multiplying their product by the sum of those powers does so as well. The quotient of the torsion-free regular module by the saturated submodule is torsion-free. Without saturation, that quotient can have $\hbar$-torsion representing an operator which becomes a product at nonzero formal coupling; counting such torsion as generic fortuity is incorrect.

The smallest power needed for absorption, when it exists, can record a useful feature of a specified regular lattice. This proposal does not claim that it is invariant under a change of weak-coupling cusp or under an exact nonperturbative duality.

## 4. A classical product relation can deform without ambiguity

Take fixed quantum-closed factors and their fixed actual product

\[
P=A\star B=P_0+\hbar P_1+\hbar^2P_2+\cdots,
\qquad P_0=Q_0K.
\]

Direct expansion gives

\[
\begin{aligned}
P-\mathbf QK
&=(P_0-Q_0K)
  +\hbar(P_1-Q_1K)
  +\hbar^2(P_2-Q_2K)+\cdots\\
&=\hbar(P_1-Q_1K)
  +\hbar^2(P_2-Q_2K)+\cdots.
\end{aligned}
\]

The quotient by $\hbar$ is a regular cochain. Nilpotence and product closure imply

\[
\mathbf Q\left(\frac{P-\mathbf QK}{\hbar}\right)=0,
\qquad
[P]_{\mathbf Q}
=\hbar\left[\frac{P-\mathbf QK}{\hbar}\right]_{\mathbf Q}.
\]

At the first order,

\[
\begin{aligned}
Q_0(P_1-Q_1K)
&=Q_0P_1-Q_0Q_1K\\
&=-Q_1P_0+Q_1Q_0K\\
&=0.
\end{aligned}
\]

Its leading classical non-exactness alone does not prove generic quantum non-exactness: incoming differentials and $\hbar$-torsion must still be excluded. Once they are excluded, the equation exhibits a surviving state as a localized product. It does not create an additional independent state.

The ring operation on quantum classes remains well-defined. If $\mathbf QB=0$, changing a factor by a quantum boundary gives

\[
(A+\mathbf QX)\star B-A\star B
=\mathbf Q(X\star B).
\]

In contrast, changing a fixed completion to $A+\hbar Z$, with $\mathbf QZ=0$, need not preserve its quantum class:

\[
[(A+\hbar Z)\star B]_{\mathbf Q}
=[A\star B]_{\mathbf Q}
+\hbar[Z\star B]_{\mathbf Q}.
\]

Same classical leading term does not mean same quantum cohomology class. This is already stated in the manuscript's `product-uniqueness-ch9-p01` and `eq-product-classical-relation`.

There is also no generic ambiguity from choosing the classical primitive. If another primitive differs from $K$ by a $Q_0$-closed cochain, the two divided remainders differ by a quantum boundary with a single allowed negative power of $\hbar$. Over regular power series their difference can be torsion; over the Laurent field their classes agree. None of this establishes which `P_1` is the actual product correction: that is a separate calculation.

## 5. The precise sense in which quantum states contract

In a complete finite physical-charge complex, use the bounded filtration by spacetime Taylor order, with $\hbar$ treated as a scalar in the Laurent field. The native selection rule says that $Q_r$ raises both Taylor orders by `r`; the `r`-th marked-product term raises each total Taylor order by `r` as well. Thus the differential preserves this filtration and multiplication respects its additive filtration.

For this bounded filtered complex, the first page is the corresponding classical cohomology and the last page is the associated graded of generic quantum cohomology. Multiplication on the last page is the associated graded multiplication. Consequently the dimension of generic quantum cohomology cannot exceed the complete classical dimension, and the surviving associated graded is obtained by successive kernels modulo images. There is no resulting canonical ring embedding of full quantum cohomology into $H(Q_0)$.

A product whose leading associated graded component is zero can have a nonzero component at a higher filtration order. This is a multiplicative extension, invisible in the leading page product. The manuscript's `eq-2-78` describes page multiplication; it does not identify that multiplication with the entire product of completed operators.

One must not instead impose the naive $\hbar$-adic filtration directly on a Laurent vector space: multiplication by $\hbar$ is invertible there, so every such filtration step is the whole space. The full $\hbar$-adic spectral sequence of the regular complex has additional powers and torsion information; it is not literally the reduced one-copy obstruction-page census. The manuscript's `ch9-rescaling-cohomology` explicitly separates regular torsion from Laurent cohomology.

An exact algebraic control uses the already discussed commuting generators $x,y$ and odd generator $K$:

\[
\mathbf Qx=\mathbf Qy=0,\qquad
\mathbf QK=x^2-\hbar y.
\]

Here $x,y$ have cohomological degree zero and $K$ degree minus one. Assigning physical weights one to $x$ and two to $y,K$ preserves a finite dimension in every weight. This is an illustrative differential algebra, not a new normalization or an asserted native SYM model.

Since $x^2-\hbar y$ is a non-zero-divisor in the polynomial ring,

\[
H^{-1}(\mathbf Q)=0,\qquad
H^0(\mathbf Q)
=\mathbb Q[[\hbar]][x,y]/(x^2-\hbar y)
=\mathbb Q[[\hbar]][y]\oplus x\mathbb Q[[\hbar]][y].
\]

The last equality is an equality of modules, obtained by division by the monic polynomial in $x$. Explicitly,

\[
x^{2r}=\hbar^r y^r,\qquad
x^{2r+1}=\hbar^rxy^r.
\]

At the classical point,

\[
H^{-1}(Q_0)=0,\qquad
H^0(Q_0)=\mathbb Q[x,y]/(x^2).
\]

Every weight has the same one-dimensional space before and after deformation, represented by $y^r$ in even weight and $xy^r$ in odd weight. All these representatives are closed. Nevertheless,

\[
[x]^2_{Q_0}=0,\qquad
[x]^2_{\mathbf Q}=\hbar[y]_{\mathbf Q}\ne0.
\]

There is no state creation, ambiguity of the product on quantum classes, or failure of nilpotence.

## 6. Minimal hypotheses for the exceptional j24 inference

The archived proposed relation is, in its existing normalization,

\[
Q_0K=P_0,\qquad
[P_1-Q_1K]_{Q_0}=-112[\omega_{\rm low}]_{Q_0},
\]

\[
\widehat F=-\frac{P-\mathbf QK}{112\hbar},\qquad
[P]_{\mathbf Q}=-112\hbar[\widehat F]_{\mathbf Q}.
\]

The proposed reclassification of $\widehat F$ as quantum monotone follows from this relation once the required input is established: $P$ is a combination of actual protected quantum products; the displayed finite-rank identity is correct with all conventions retained; the divided expression is a regular closed lift of the intended classical class; and its generic class is nonzero. The proof of membership is then the last equation divided by the invertible scalar $-112\hbar$.

This proposal does **not** independently verify the coefficient `-112`, evaluate its marked graphs, or certify all of its native ranks. It does not upgrade the archived relation to a new independent graph check.

In particular, solving only

\[
Q_0P_1=-Q_1P_0
\]

at finite rank leaves freedom to add any $Q_0$-closed cochain, including the class being tested. A formal-complex uniqueness argument can remove that freedom in cohomology only if the complete formal target cohomology vanishes, the actual marked product obeys that same formal identity, and the formal-to-finite-rank map sends formal boundaries to the native boundaries. Those hypotheses must be separately checked. A zero residual in a chosen Ward solution does not, by itself, choose the actual product.

The target must also be the same representation space. In particular, a vanishing statement for a highest-weight complex cannot be applied directly to a raw correction which is not highest-weight. An equivariant highest-weight projection of the full product is allowed when it commutes with the quantum differential and preserves the protected-product span. This is a linear symmetry projection, with no change of normalization. It must be displayed explicitly in the comparison; a primitive for the projected difference does not, by itself, prove that the raw unprojected difference is a boundary.

Even a verified exceptional relation settles that class and its established charge block, not the whole SO7/USp6 ring or all SO/Sp levels. A simultaneous claim of complete pairing requires complete native survivor spaces and complete product images on both sides. The older census contains explicit missing sectors and conditional ranks.

Cartan invisibility is a separate property. A class can be a product of protected generators while its classical Cartan restriction vanishes. Classical fortuity, classical Cartan invisibility, and this proposed quantum product membership should be recorded as three separate questions. The pagewise Cartan maps in the manuscript do not automatically supply a multiplicative Cartan map for the full quantum ring.

## 7. Exact finite-block computation, and its limit

With complete incoming and outgoing $\mathbf Q$ matrices and every allowed protected product in one common native coordinate frame, the generic dimensions are

```text
quantum cohomology dimension
  = chain-block dimension - rank(outgoing Q) - rank(incoming Q)

quantum monotone dimension
  = rank[incoming Q | all actual quantum products] - rank(incoming Q)

quantum fortuitous dimension
  = chain-block dimension - rank(outgoing Q)
    - rank[incoming Q | all actual quantum products].
```

A candidate must be closed and non-exact. It is monotone precisely when appending its column does not raise `rank[incoming Q | all actual quantum products]`. Exact rank over the rational-function field suffices when all entries lie in that field; extending scalars to Laurent series preserves rank.

If the product list is incomplete, its rank supplies only a lower bound on the monotone dimension. Nonmembership in that partial span is undetermined. Truncation at a fixed order gives an all-order answer only with a proof that every omitted term vanishes or cannot affect the requested rank. Infinite formal series without a completeness or termination theorem do not give an automatic finite decision procedure.

Existing complete differential computations need not be replaced merely because the product has higher corrections. They determine survivor dimensions and obstructions. Computing the full quantum ring, its relations, and this new classification additionally requires actual product columns and saturation. Reusing a leading classical multiplication table for these extra questions is insufficient.

## 8. Why the proposal has content

The definition does not guarantee a zero fortuitous quotient. A useful obstruction follows when coefficientwise zero-jet projection sends the full quantum differential to $Q_0$, sends the actual product to ordinary multiplication, and sends every protected generator coefficient into the classical graviton space. These hypotheses follow in the native construction only after checking its grading and generator identification.

Suppose a closed quantum class has zero-jet leading term classically outside the graviton product span. If it were in the generic quantum product image, clear its finitely many negative powers of $\hbar$, project to zero jets, and compare the coefficient at the power used to clear them. The left side is its original leading zero-jet class; the right side is an ordinary graviton product combination plus a $Q_0$ boundary. This contradicts the assumed classical nonmembership. The same argument excludes torsion of this closed lift. It is a conditional structural obstruction to absorption, independent of S-duality and of the j24 coefficient.

Conversely, a positive-Taylor-order class may enter the saturation through a deformed product relation. The j24 question is exactly such a test. Either outcome is allowed by the definition. The definition cannot be fitted retrospectively by choosing contact terms or completing a protected generator with the desired fortuitous class.

In a complete finite level, if every classical monotone has an all-order closed product completion and $rank(d_1)=f$, with the archived $h,f$ denoting classical cohomology and fortuitous dimensions, then

\[
\dim\ker d_1=h-\operatorname{rank}d_1=h-f
=\dim(\text{classical monotone subspace}).
\]

The kernel is exactly that subspace. Its classes already have closed product completions, so every remaining page is exhausted by products and the generic fortuitous quotient vanishes. This is a nontrivial conditional deduction from complete differential data. It is not an independent computation of the product table, and modular inputs retain their original certification limits.

## 9. Rank covering, finite-rank identities, and S-duality

Classical product monotones are identified with graviton products in Chang–Lin, *Violation of S-duality in classical Q-cohomology*, section 2, equations (2.7)–(2.10): <https://arxiv.org/pdf/2510.24008>. A quantum equivalence with the covering-based notion requires further input:

1. A quantum covering complex and finite-rank specialization maps commuting with the quantum differential.
2. Compatibility of those maps with the actual quantum product, at least on cohomology, and compatible protected-generator images.
3. A proof that the covering cohomology image equals the product-generated image. Product compatibility alone proves only the inclusion obtained from generators that lift to the covering.

The finite-rank kernel must be stable under the differential and the product must descend to the quotient. An identity that is literally zero as a native finite-matrix cochain remains zero under any well-defined native linear operation. An equality only modulo $Q_0$-boundaries is different: it can deform as in section 4. Nor may an ordinary trace relation be imposed directly on a formal **quantum product presentation** before proving compatibility of that presentation with native cochains. These distinctions prevent a supposed trace identity from silently discarding a contact term.

Assuming an exact S-duality that intertwines the chosen supercharge, preserves the protected operator product, and maps the full intrinsic half-BPS multiplets to their dual multiplets, it preserves the generated subalgebra. It therefore induces an isomorphism of the fortuitous vector quotients, including their dimensions and their module actions. The preservation of intrinsic half-BPS spaces and the OPE origin of a protected ring are explained in Kapustin–Witten, section 5.4: <https://arxiv.org/pdf/hep-th/0604151>.

This is a covariance statement about a fixed definition under a hypothesized exact equivalence. It is not a proof of that equivalence and not an independent duality test. A substantive test must compute the actual products, relations, survivor dimensions and an operator dictionary on both sides without imposing the desired match.

Formal perturbative classifications at two weak-coupling cusps do not alone construct the exact physical duality. Instanton corrections, the formal-to-physical operator comparison and continuation in the coupling remain distinct requirements. This proposal provides a compatible target for the strongest SO7/USp6 statement; it does not assert that existing selected sectors prove that statement, or that all known SO/Sp data have already been completely paired.

## 10. Provenance and proposed use

This document refines the prior [quantum monotone coverage audit at commit 1495556089a33253fa20eb0dd6c74028a908946e](https://github.com/lbotao399-stack/quantum-lifts-results/blob/1495556089a33253fa20eb0dd6c74028a908946e/algorithms/quantum_monotone_audit_20261204/README.md). It retains its product-based scope while making torsion, saturation, unique membership, filtration and covering compatibility explicit.

The current manuscript was read at [commit dce551d92bb68944579064e256fbc07a797deca6, main.tex](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex), blob `ffa0f071313c32d7dd05d53165c4a2b81ee61b29`. The labels cited above, rather than historical line numbers, identify its relevant statements.

The j24 input is the [historical product package at commit 9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/README.md); its current independent verification status belongs to the accompanying strict audit, not to this definition.

Suggested manuscript usage: state this as a proposal after the distinction between the page ring and the full quantum ring. Keep classical fortuity for the existing differential-exhaustion bounds. Introduce the proposed generic product quotient only for completed quantum operators, and record its relation to the rank-covering definition as an open compatibility problem.
