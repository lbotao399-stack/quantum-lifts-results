# Proposal: a completion-identification layer for the quantum BPS ring

Date: 2026-12-04 (Asia/Shanghai).

## 1. The decision to be made

The existing quantum-lift algorithm decides obstruction equations and surviving subquotients. A second, separate task is to identify **which quantum observable** is meant by a classical label. This proposal adds that identification layer while preserving every homogeneous correction in the existence calculation.

Use the manuscript's `Q_0`, full `\mathbf Q`, `\hbar`, `\mathcal O_s`, `\star`, and the repository's native charge labels. A completion is regular unless explicitly localized. No change of normalization is proposed.

Three outputs must be distinguished:

1. A classical class admits a closed regular completion.
2. A chosen completion defines a nonzero generic quantum class.
3. A specified physical or computational prescription uniquely selects that class.

An incoming-hit classical direction can be completed by adding a higher-order existing survivor. This does not restore an additional independent BPS state. Consequently output 2 cannot replace the spectral-sequence survivor calculation, and output 1 cannot replace output 3.

## 2. What is already fixed before the completion problem starts

Record the quantum theory and the full space in which the problem is posed:

- the QME solution, physical couplings and any assumptions connecting the twist to physical operators;
- the local-operator complex, finite-colour relations, complete physical charges, parity, symmetry representation and locality restrictions;
- the coefficient field, regular versus Laurent coefficients, and the native homogeneous loop grading;
- the complete incoming and outgoing differential maps, including every allowed higher-loop term;
- the actual quantum product prescription if the selected observable is a composite;
- the classical class and, for an actual polynomial output, a chosen representative.

Changing the QME action is a different deformation problem. Changing a local operator insertion while keeping the action fixed is allowed completion mixing. Changing all operator coordinates while transporting the product and correlators is a coordinate equivalence. These operations must not be conflated.

## 3. Existence must be solved before fixing

In the native N=4 grading, a correction to `C^Y(lambda)` lies in

\[
\mathcal O_s\in C^{Y-s}(\lambda-sd),
\qquad d=(1,1,1;-1,-1).
\]

Here `Y`, `lambda` and `d` are the existing repository conventions. This does not permit an arbitrary scalar power series times the same native representative if the multiplication violates the prescribed total grading. The set of allowed corrections must be declared explicitly.

For a finite homogeneous problem, assemble all unknown corrections and every nonzero coefficient of

\[
\begin{aligned}
Q_0\mathcal O_1+Q_1\mathcal O_0&=0,\\
Q_0\mathcal O_2+Q_1\mathcal O_1+Q_2\mathcal O_0&=0,\\
Q_0\mathcal O_3+Q_1\mathcal O_2+Q_2\mathcal O_1+Q_3\mathcal O_0&=0.
\end{aligned}
\]

Continue through the proved termination bound. A last operator coefficient need not be the last equation unless the native output grading proves that all later differential terms vanish. Do not freeze a particular solution of an early equation before solving later equations.

The already published [coupled SU3 solver](https://github.com/lbotao399-stack/quantum-lifts-results/blob/69ef46a7cfc787723a84c9de6b02b921dd3ddb5b/algorithms/su3_second_correction_20261118/README.md) preserves this freedom. Its production first-correction nullspace has 10,308 parameters; that count is not a count of all-order free completions. The complete closure problem can constrain those parameters. This proposal preserves its treatment rather than replacing it with a premature gauge choice.

## 4. The exact ambiguity that must be removed

Once one completion exists, the quantum-class fibre over the chosen classical class is

\[
[\mathcal O]_{\mathbf Q}+\hbar H(\mathbf Q),
\]

with the allowed homogeneous sector understood. The effective parameters are the image of multiplication by `hbar`, not an arbitrary basis of `H(Q_0)`. The redundancy is

\[
\hbar[Z]_{\mathbf Q}=0.
\]

The [classification proof](CLASSIFICATION_REVIEW.md) derives this without assuming torsion-freeness. Before localization, annihilation by one power and annihilation by some power are different conditions.

At the finite-matrix level, the inputs are the full incoming and outgoing quantum maps and the classical reduction map **to classical cohomology**. The reduction of every quantum boundary must vanish. For a literal leading representative instead, first impose that representative and retain only boundaries that preserve it; the two contracts must not be mixed.

The allowed differences are the joint kernel of the outgoing differential and the classical reduction. Divide that kernel by the image of the incoming differential. These are exactly the independent completion parameters. The included `finite_completion.py` provides an exact rational reference implementation for already assembled, declared-complete finite input. It does not certify native-space completeness on behalf of its caller.

## 5. Two complete fixing options

### A. Deterministic computational fixing

Freeze the native basis order. Solve the **entire** affine system using exact row reduction. Choose one recorded representative of each independent completion parameter and set its coefficient to a recorded prescribed value. Then fix the remaining boundary freedom using a recorded complement to the boundary space.

This gives a reproducible class and a reproducible polynomial. Its certificate must include the particular solution, the complete homogeneous kernel, the boundary basis, the ambiguity quotient basis, and the selected conditions. An independent checker verifies closure, the leading classical class, exact ranks, and that no undetermined quotient direction remains.

This is a convention. A different basis order can select a different class. It is not a claim that the selected polynomial is an intrinsic physical observable.

### B. Physical fixing

Specify a renormalized source for the desired insertion, the regulator and bare insertion, all finite source-linear counterterms, and the Ward-compatible multipoint contact prescription. This defines the operator by a source derivative. Alternatively, prescribe a complete set of physical pairings whose restriction to the completion ambiguity has zero kernel. Check existence and full rank, rather than assuming that a few correlators suffice.

A two-point norm alone leaves rotations in degenerate protected spaces. Being a conformal primary need not distinguish primaries with identical representation labels. A harmonic condition fixes a representative of a quantum class only after a compatible inner product and the class have been chosen. None of these conditions alone is a universal solution to completion identification.

For regular power-series fixing, an invertible pairing matrix over the Laurent field is not by itself an existence proof: solving the constraints can require negative powers. Check that the prescribed right-hand side lies in the regular image. A unit determinant gives a sufficient regular inverse when the matrix is square; a determinant with positive `hbar` valuation requires the corresponding divisibility conditions. The finite homogeneous classifier avoids this issue by solving all allowed coefficient slots over the original rational field.

The two fixing options may be combined: first physically identify the class, then choose a deterministic cochain representative. The physical-to-twist matching remains an explicit input wherever it is not yet proved.

## 6. Product fixing cannot preserve every classical relation

For a prescribed graviton polynomial, fix its full protected quantum inputs and evaluate it using the actual marked product. This fixes its product class. Equivalent choices of parenthesization or cochain representatives are controlled by the ring theorem.

There cannot in general be a linear, multiplicative completion map from the entire classical graviton ring to the quantum ring that both preserves all classical relations and agrees with these fixed protected inputs. The audited Sp3 relation gives a direct contradiction:

\[
[P_0]_{Q_0}=0,
\qquad
[P]_{\mathbf Q}=-112\hbar[\widehat F]_{\mathbf Q}\ne0.
\]

A linear map sends the classical zero class to zero. A multiplicative map agreeing with the fixed generators sends the same polynomial to `[P]`, which is nonzero. Thus those requirements cannot all hold. This is a failure of a multiplicative classical-to-quantum section, not a failure of the quantum ring axioms.

The statement is made for the fixed protected-input dictionary. Whether another admissible generator redefinition trivializes a chosen presentation is a separate deformation-equivalence question. The mere existence of the coefficient `-112` in one presentation does not settle all such redefinitions.

## 7. Quantum fortuity and classical labels

The proposal in the [strict audit](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md) classifies a **specified quantum class** by membership in the subalgebra generated by the full protected quantum multiplets, after the stated localization or saturation. This remains a unique membership question.

Attaching that label to a classical class requires more. A sufficient condition is that every allowed completion difference lies in the protected-product image. Then all its completions have the same image in the quantum-fortuity vector quotient. In particular, if one completion belongs to the protected-product image, all do.

If the allowed difference space is not contained in that image, a classical label need not determine a unique quotient element. It does not follow that both binary labels occur in every such fibre: the translated ambiguity subspace may avoid the protected image entirely. The full affine membership problem must be checked.

One should store the selected quantum completion and its fixing data alongside any classical label. A claim of completion-independent classification requires an additional proof about the entire ambiguity space. The j24 note in this package supplies that proof in the declared native homogeneous sector: both correction-slice upper ranks are freshly reconstructed, actual protected products span all 129 first-correction classes, and the last correction has zero classical cohomology. All-order product closure and exclusion of incoming Cartan-visible images use the explicitly cited manuscript theorems.

## 8. Duality-compatible fixing

An operator dictionary for SO7 and USp6 needs full quantum inputs, not only equal classical charges. The preferred order of work is:

1. Independently fix the intrinsic protected multiplet spaces and their normalization/source conventions.
2. Compute their actual product images and relations.
3. Supply or calculate the duality action on those inputs and compare the induced products.
4. For additional classes, record the full completion ambiguity and test enough independent pairings to determine the proposed dictionary.

Requiring covariance under an unspecified S-duality map cannot by itself select a unique frame. Residual transformations may commute with the duality map. Perturbative series at one cusp do not establish their nonperturbative continuation to the other cusp.

As an additional physical proposal, a specified connection, base frame and path can identify operator classes along a physical conformal manifold. The N=4 half-BPS primary bundle is known to be flat; this is useful locally but does not identify a reference frame or establish flatness of the complete fortuitous sector. See [the literature review](SOURCES_AND_PHYSICS.md). Formal `hbar` must not be identified with a physical coupling-space coordinate without a matching calculation.

## 9. Repository output contract

A completed operator record should carry:

- immutable differential, finite-colour basis and convention pins;
- the classical class and declared native correction slices;
- the complete closure equations and termination justification;
- the ambiguity quotient, regular torsion qualification and generic-survival status;
- the fixing method and every independent fixing value;
- the full quantum-product input recipe when applicable;
- the exact closure and uniqueness receipts;
- the physical matching assumptions and any still-missing correlators.

The principal scientific connection is to gate L-F05, which asks for a fully specified product table. This work supplies the completion-identification prerequisite and exact controls. It does not meet that gate's complete window and independent-prediction requirements. Gate F-A03 already requires retaining homogeneous freedom. No score is awarded for this note or for repeating that rule.
