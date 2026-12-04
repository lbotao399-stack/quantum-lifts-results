# Physical interpretation and fixing of quantum-completion freedom

Date: 2026-12-04. Status: research note; no new physical correlation function or nonperturbative duality map is computed here.

## Scope and existing notation

Use the manuscript's full differential `Q` (written `\mathbf Q` below), classical differential `Q_0`, formal parameter `\hbar`, marked product `\star`, closed completion `\mathcal O`, and closed mixing operator `Z`. Every allowed mixing must respect all conserved physical charges, parity, locality, gauge invariance, and the prescribed formal degree. Letter length by itself is not a conserved physical grading of the completed operator. The source manuscript is [main.tex at dce551d92bb68944579064e256fbc07a797deca6](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex), especially `product-uniqueness-ch9-p01`, `eq-lift-finite-freedom`, `eq-product-finite-redefinition`, and `eq-finite-action-QME`.

The coefficient-ring distinction matters: regular operators have nonnegative powers of `\hbar`; the generic formal theory allows `\hbar^{-1}`. Neither is automatically a convergent family in the physical Yang--Mills coupling, and neither alone establishes nonperturbative completion.

The native homogeneous loop/letter/Taylor convention is an additional restriction, beyond conserved physical charges. In that convention the `r`-th correction of the j24 lower class lies in its prescribed shifted slice. The statement that there are **129** homogeneous completion directions applies only to that declared grading and the complete sector proof recorded with it. A physical source redefinition that respects physical charges but not this additional formal grading can include a scalar finite renormalization such as `\mathcal O\mapsto(1+\hbar)\mathcal O`; it is not counted by that 129-dimensional slice. No claim that the full physical source-renormalization freedom has dimension 129 is made.

## 1. Four operations that must be distinguished

### A. Change a representative of one fixed quantum class

An addition `\mathbf QX` changes the local representative but preserves `[\mathcal O]_{\mathbf Q}`. Ward identities remove this change in observables defined on the relevant Q-cohomology, subject to the specified contact prescription and absence of boundary/anomaly contributions. This does **not** assert that a Q-exact local operator vanishes in every correlation function with arbitrary, non-Q-closed physical insertions.

### B. Select a different quantum observable with the same classical limit

For two closed completions with exactly the same leading operator,

\[
\mathcal O'=\mathcal O+\hbar Z,\qquad \mathbf QZ=0.
\]

The two quantum classes agree exactly when `\hbar[Z]_{\mathbf Q}=0`. In a regular cohomology with torsion, nonzero `[Z]` may still satisfy that equation. In generic cohomology, agreement is equivalent to the localized `[Z]` vanishing.

If `\hbar[Z]` is nonzero, choosing `\mathcal O'` instead of `\mathcal O` chooses a different element of the same theory's observable space. Q-closure alone does not distinguish them. Their products with fixed probes obey the manuscript's exact equation

\[
[(\mathcal O+\hbar Z)\star B]_{\mathbf Q}
=[\mathcal O\star B]_{\mathbf Q}
+\hbar[Z\star B]_{\mathbf Q}.
\]

Consequently the operator identification can matter in measurements. A nonzero cohomology difference is detected by some pairing only if the relevant pairing is nondegenerate. That nondegeneracy and the map to physical untwisted observables must be supplied, not inferred from a formal cohomology computation.

### C. Relabel a complete operator basis, with all data transformed

A local invertible operator redefinition that is the identity at order zero can transport the differential, product, and source couplings simultaneously. The transported theory has an isomorphic cohomology ring. Correlators and product coefficients transform as tensors; this is not new dynamics. The redefinition must actually exist on the complex, preserve the stated physical restrictions, and be invertible. An arbitrary single completion shift is not automatically a global local chain automorphism of the entire operator algebra.

Even a valid linear change of coordinates need not be an automorphism of the originally written multiplication table. It becomes an algebra isomorphism when the multiplication is transported too, as explicitly stated in `eq-product-finite-redefinition`.

### D. Change the quantum action at zero source

A new solution of the QME can change the full differential and the physical couplings. The manuscript requires

\[
\mathbf Q_L\bigl(I'[L]-I[L]\bigr)
+\frac12\bigl(I'[L]-I[L],I'[L]-I[L]\bigr)_L=0.
\]

Infinitesimal Q-exact action deformations and their admissible integrated BV canonical transformations describe an equivalence. A non-exact infinitesimal action class is a candidate physical deformation; it can have higher-order obstructions and must solve the displayed finite equation. This action-deformation problem is separate from choosing a completion of an insertion in a fixed theory.

## 2. Operational ways to fix a completion

### 2.1 Source prescription

Specify the renormalized generating functional with a source coupled to the selected classical insertion (and, when needed, the full symmetry multiplet of sources). Fix:

1. the zero-source renormalized action and physical couplings;
2. the regulator and the renormalization conditions;
3. the bare insertion and the local operator basis;
4. every allowed finite counterterm linear in the source;
5. the contact-term prescription for multiple source derivatives;
6. a representative convention for Q-exact terms if an actual local polynomial, rather than a class, is required.

The renormalized source derivative defines the completed insertion. A symmetry-allowed finite source-linear counterterm proportional to `\hbar Z` realizes the freedom `\mathcal O\mapsto\mathcal O+\hbar Z`. It vanishes at zero source and therefore need not change the underlying theory. Source-quadratic and higher counterterms address multipoint contact prescriptions; they are not fixed just by specifying one insertion.

This gives a complete operational definition when all listed data and Ward constraints are fixed and a solution exists. Saying only "minimal subtraction", "normal ordering", or "Q-closed" does not specify all these data. A fixed bare definition and regulator are part of any use of minimal subtraction.

### 2.2 Correlator conditions in a complete finite sector

Fix a complete basis of admissible quantum classes with the same conserved charges, and a complete set of probes whose pairing on the surviving ambiguity is nondegenerate. Prescribe all those pairings for the desired insertion. The resulting linear equations determine the quantum class uniquely when the pairing matrix has full rank; they do not by themselves select a cochain representative.

The completeness and rank conditions must be checked. A finite list of lower-loop correlators only fixes the corresponding finite jet. A two-point norm fixes a length, not a vector: degenerate BPS operators admit unitary rotations preserving that norm. Diagonalizing the dilatation operator also leaves rotations inside an exactly degenerate protected subspace. Superconformal-primary conditions remove mixing with some descendants but leave degeneracies among primaries with identical representation labels.

### 2.3 Protected generators and the marked product

For a chosen product observable, first fix the **full quantum** protected-generator space, its physical identification, normalization conventions, and any desired basis. Then evaluate the prescribed graviton polynomial using the fixed marked product. This chooses a product completion; solving the Ward equation for an arbitrary completion of the resulting classical polynomial need not reproduce it.

An invertible change of basis wholly within the same intrinsic protected-generator space preserves the subalgebra generated by that space. It may change individual coefficients and the written polynomial. Mixing a protected generator with an arbitrary class that is merely closed under one supercharge can change the input space and is not allowed without checking the full protected-multiplet conditions.

This is why the quantum-monotone proposal uses an intrinsic full protected space instead of an arbitrary lift of every classical graviton basis vector.

### 2.4 Mathematical normal form

A chosen complement to boundaries and a chosen solution of the effective obstruction problem can give a deterministic representative. This is an algorithmic convention, not an intrinsic physical principle. The complete coupled obstruction equations must be solved: setting every higher classical-cohomology component to zero can prevent an otherwise valid all-order completion. The accompanying classification note treats this issue explicitly.

## 3. The j=24 relation demonstrates the distinction exactly

Use the previously audited `P`, `K`, and `\widehat F`:

\[
\widehat F=-\frac{P-\mathbf QK}{112\hbar}.
\]

Multiplying by `112\hbar` gives

\[
112\hbar\widehat F=-P+\mathbf QK,
\qquad
P+112\hbar\widehat F=\mathbf QK.
\]

Both `P` and `\mathbf QK` are closed, and both have the classical leading operator `P_0=Q_0K`. Nevertheless,

\[
[P]_{\mathbf Q}=-112\hbar[\widehat F]_{\mathbf Q}\ne0,
\qquad
[\mathbf QK]_{\mathbf Q}=0.
\]

Thus the same classical leading operator admits an exact completion and a non-exact completion. The non-exact completion here is selected by the fixed graviton-product recipe. Replacing it by `\mathbf QK` does not compute that same product with another representative; it changes the selected quantum observable.

This is an algebraic consequence of the [strict j24 audit](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9feaf50ab2757154874542bf1ad8d7e0a49ed1c3/algorithms/quantum_ring_strict_audit_20261204/README.md), not a new numerical calculation.

Also distinguish the selected `\widehat F` from an arbitrary completion of the classical `\omega_{\mathrm{low}}`: adding `\hbar Z` can in general alter membership in the protected-product image if the added class is outside that image. It would be incorrect to assign a completion-independent quantum-fortuitous label to every classical class without proving that all allowed mixing stays inside the required subspace. This statement does not assert that such an additional direction is present in the audited j24 charge sector; its existence must be determined by the complete sector computation.

## 4. Coupling-space transport: a stronger physical fixing proposal, with limits

The primary literature gives a geometric way of comparing operators at different **physical** couplings. Local operators form bundles over conformal manifolds. In a CFT, the operator-state correspondence identifies a suitable operator connection with a Berry connection. Chiral-primary bundles in four-dimensional N=2 theories obey tt* equations. These are established results, not conclusions of the present cohomology calculation. [1,2]

A specified connection, initial frame, and path fix parallel transport. A metric by itself does not determine such a frame. If the connection has curvature, transport generally depends on path. If it is flat, transport is path independent within a simply connected patch, but a starting frame is still needed; flatness alone does not determine global holonomy on a quotient with nontrivial loops.

There is an important **N=4 exception to a generic-curvature argument**: the connection on the 1/2-BPS superconformal-primary bundle in four-dimensional N=4 SYM is flat. Niarchos gives a direct proof in Appendix C and reviews the tt* derivation in the introduction. [3] One should therefore not argue that a known nonzero curvature prevents fixing this half-BPS sector. Flatness supplies a useful local transport condition once a reference frame is chosen.

Three limitations remain:

1. This half-BPS result is not a proof that the full 1/16-BPS Q-cohomology bundle, or every fortuitous class, is flat.
2. The behavior of all descendant operators also requires transporting the supercharges and the multiplet conventions. A flat-primary result alone does not fix every descendant convention.
3. The manuscript's formal loop parameter is not automatically a coordinate on the physical conformal manifold. Matching the holomorphic-twist prescription to this physical connection is an additional calculation. No such matching, curvature, or duality holonomy is computed in this note.

Exact S-duality can constrain compatible choices at dual points if its full action on protected multiplets, products, and normalization is supplied. Covariance under an unspecified duality map does not by itself select a unique frame: residual transformations commuting with that map can remain. Nor does a perturbative expansion at one weak-coupling cusp determine a global nonperturbative identification without extra input.

## 5. What would count as new physics?

The existence of completion freedom is operator mixing, already present in the manuscript. It is not by itself evidence for a new coupling, extra BPS states, or a failure of the ring theorem.

Concrete mixing can nevertheless be physically necessary. The Konishi/protected-descendant example in N=4 SYM exhibits distinct renormalized mixtures of the same bare operators, constrained by different conformal properties; an explicit mixing matrix was calculated through order `g^4`. [4] This is a useful precedent for taking operator identification seriously without treating every basis coefficient as an invariant.

For this project, substantive targets include:

- the invariant class or rank of multiplicative extensions once the full differential, marked product, and intrinsic protected input space are fixed;
- normalized nondegenerate correlators or OPE tensors detecting the selected classes;
- a physical source prescription that matches the computed holomorphic-twist products;
- transport curvature or holonomy of the relevant surviving BPS sector, when actually computed;
- compatibility of the full protected-product image with the SO/USp duality map.

Individual mixing coefficients depend on the operator conventions. Nonvanishing and ranks can be invariant under the declared invertible equivalences; that invariance must include the product, filtration, and protected subspace that the observable uses. The audited `-112` coefficient is tied to the native conventions and is not claimed to be a universal normalization-independent number.

## Primary sources and precise scope

1. K. Papadodimas, **Topological Anti-Topological Fusion in Four-Dimensional Superconformal Field Theories**, JHEP 08 (2010) 118, [arXiv:0910.4963v2](https://arxiv.org/abs/0910.4963v2), [full text](https://arxiv.org/html/0910.4963v2). Supports the conformal-manifold operator-bundle description and four-dimensional tt* constraints; it does not supply the current project's arbitrary fortuitous completion.
2. M. Baggio, V. Niarchos, K. Papadodimas, **Aspects of Berry phase in QFT**, JHEP 04 (2017) 062, [arXiv:1701.05587v2](https://arxiv.org/abs/1701.05587v2), [full text](https://arxiv.org/html/1701.05587v2). Section 8 relates the operator connection to the Berry connection through state-operator correspondence; sections 6--7 discuss supersymmetric examples. No blanket flatness theorem for all BPS states is used here.
3. V. Niarchos, **Geometry of Higgs-branch superconformal primary bundles**, Phys. Rev. D 98 (2018) 065012, [arXiv:1807.04296v1](https://arxiv.org/abs/1807.04296v1), [full text](https://arxiv.org/html/1807.04296v1). Introduction and Appendix C: flatness of the 1/2-BPS primary bundle in 4d N=4 SYM; sections 1--2 distinguish metric compatibility, non-renormalization, and flatness. Flatness is used locally and does not by itself fix a base frame or global duality monodromy.
4. B. Eden, C. Jarczak, E. Sokatchev, Ya. S. Stanev, **Operator mixing in N=4 SYM: The Konishi anomaly revisited**, Nucl. Phys. B722 (2005) 119--148, [arXiv:hep-th/0501077v2](https://arxiv.org/abs/hep-th/0501077v2). Concrete protected/unprotected descendant mixing and conformal constraints, with a two-loop mixing calculation. It is precedent, not evidence for the specific j24 coefficient.

The fixing prescriptions and the application of the exact j24 identity above are deductions in this note. They are separated from the established scope of the cited physical results.
