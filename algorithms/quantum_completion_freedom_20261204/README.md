# Quantum-completion freedom, complete fixing, and the j=24 test

Date: 2026-12-04 (Asia/Shanghai).

## Results

**A classical cohomology class does not generally determine a unique quantum operator.** At fixed quantum theory, its nonempty regular completion fibre is

\[
[\mathcal O]_{\mathbf Q}+\hbar H(\mathbf Q),
\qquad
[\mathcal O+\hbar Z]_{\mathbf Q}=[\mathcal O]_{\mathbf Q}
\iff \hbar[Z]_{\mathbf Q}=0.
\]

The native charge and locality restrictions apply to every term. This is consistent with the existing manuscript theorem `eq-lift-finite-freedom`. Choosing a representative modulo quantum boundaries does not fix a genuine completion mixing direction. A complete fixing requires additional operator/source data or an explicitly declared computational convention.

**New complete native result:** the previously audited USp(6) `j=24` class has **exactly 129 independent completion parameters** in its stated loop-homogeneous, flavour-highest-weight, dotted-spin-singlet sector. All 129 parameters are protected-product mixing. Consequently every completion in this entire fibre is **generic quantum monotone** under the actual-protected-product definition. The verdict is independent of these completion choices.

The number 129 applies to this declared native homogeneous convention. It is not the unrestricted freedom at fixed physical charges: arbitrary scalar power-series rescalings, for example, can leave the declared coefficient grading. It counts choices of operator completion, not 129 additional BPS states.

| Document | Contents |
|---|---|
| [Exact classification](CLASSIFICATION_REVIEW.md) | Full fibre, reduction exact sequence, torsion, obstruction equations, no universal natural fixing, and a counterexample to premature zeroing of corrections |
| [Native j24 theorem](J24_REVIEW.md) | Fresh rank certificates, 129 actual protected-product directions, complete ambiguity count, classification independence and relative fixing |
| [Fixing proposal](FIXING_PROPOSAL.md) | An executable identification layer, complete finite-sector contract, physical source conditions, product compatibility and duality scope |
| [Physical meaning and sources](SOURCES_AND_PHYSICS.md) | Observable mixing, changes of coordinates, action deformations, correlator fixing and coupling-space transport |
| [Independent theorem review](INDEPENDENT_THEOREM_REVIEW.md) | Exhaustion, torsion exclusion, native homogeneity and highest-weight qualifications |
| [Protected-span review](PROTECTED_SPAN_REVIEW.md) | Why formal closure or Cartan visibility alone was insufficient, and how actual product recipes close the gap |

## 1. What was computed afresh

The starting classical class and normalization are those of the [strict ring audit](../quantum_ring_strict_audit_20261204/README.md):

\[
\omega_{\mathrm{low}}\in(5,2,2;1,1)_9,
\qquad
\widehat F=-\frac{P-\mathbf QK}{112\hbar}.
\]

The subscript is letter length, and the five entries use the existing manuscript charge convention. The complete homogeneous corrections are:

| Coefficient | Sector | Exact classical cohomology dimension | Evidence |
|---|---|---:|---|
| Leading class | `(5,2,2;1,1)_9` | `7294−4336−2957 = 1` | Replayed in the preceding strict audit |
| First correction | `(4,1,1;2,2)_8` | `4678−2591−1958 = 129` | Both differential minors and character dimensions reconstructed here |
| Second correction | `(3,0,0;3,3)_7` | `476−267−209 = 0` | Both differential minors and character dimensions reconstructed here |
| Higher corrections | Negative second and third component degree | `0` | Native grading |

The four new nonzero minor determinants at prime 1000003 are respectively 412415, 513299, 55384 and 393895. Rational upper bounds follow from exact character dimensions and nilpotence. The first-slice lower bound is independently supplied by actual protected products, so the dimension 129 is exact over characteristic zero, not inferred from a modular nullity.

The new product construction gives 129 explicit highest-weight recipes using 1,550 distinct graviton monomials and 295 protected trace factors. All factors satisfy literal `Q0=Q1=0`; all higher orders vanish by component degree. There are 885 checked factor raising equations. An independent partition-based Cartan expansion gives an exact nonzero integer determinant with residues 227242 modulo 1000003 and 361593 modulo 1000033.

The marked-product theorem supplies closed quantum products. Their Cartan-independent leading classes and the manuscript's Cartan-residual theorem exclude incoming maps and torsion. This separates outgoing closure from incoming protection. Highest weight is verified first in the free protected-generator algebra and then transported to full quantum cohomology; a raw ordered marked cochain need not be highest weight.

The selected finite-colour minors are also rebuilt by a no-solve verifier from integral source polynomials, specified evaluation seeds and coordinates. It checks every reconstructed minor entry, matrix hash and determinant. Compact witness files replace large dense matrix dumps. A separate standard-library replay verifies the attachment's 129 integer cycles and their Cartan independence.

## 2. What uniquely fixes the j24 class

For the already specified actual protected polynomial `P`, impose

\[
\boxed{-112\hbar[\mathcal O]_{\mathbf Q}=[P]_{\mathbf Q}.}
\]

Every completion difference in the native fibre is `hbar` times a combination of the 129 protected products, and no nonzero such combination is torsion. The condition therefore selects one **regular quantum class** in that fibre. It still leaves the ordinary freedom to change a cochain representative by a full quantum boundary.

The classical primitive is not the source of the 129 parameters. Its complete highest-weight source has

\[
1861-712-1149=0.
\]

Consequently two primitive choices differ by a classical boundary and the divided remainders differ by a **regular quantum boundary**. This is stronger than the generic primitive-independence statement, and is restricted to the certified source sector.

This fixing is relative to the actual protected-product prescription. It does not produce that prescription from the classical class alone. Nor does this release tabulate every higher trace coefficient: fully expanding the reference still requires the marked `P2,P3` and associated `Q2K,Q3K` contributions. The quantum class and its fixing condition are defined exactly by the already specified all-order product.

## 3. Why this does not contradict the BPS ring construction

For the same literal classical operator `P0=Q0K`, both `P` and `QK` are closed completions, but

\[
P+112\hbar\widehat F=\mathbf QK,
\qquad [P]_{\mathbf Q}\ne0,
\qquad [\mathbf QK]_{\mathbf Q}=0.
\]

The extra information choosing `P` is the actual protected-product recipe. Replacing that observable by `QK` is not a representative change of the same product class. A universal multiplicative completion map preserving all classical relations and agreeing with the fixed protected inputs cannot exist in this example. The full quantum ring remains well defined.

The current manuscript already contains the basic completion freedom and the possibility of quantum remainders of classical relations. This release adds the exact fibre/existence analysis, a precise fixing protocol and the complete native j24 ambiguity calculation. It does not require retracting those manuscript theorems.

## 4. Executable finite fixing

`finite_completion.py` accepts already assembled complete rational incoming, outgoing and classical-cohomology-reduction matrices. It validates nilpotence and zero reduction of boundaries, solves the full affine closure system, and returns the quantum-boundary basis, the zero-reduction cocycle basis, and their ambiguity quotient. It then records one deterministic fixing convention. An infeasible system returns an exact separating functional.

The complete-sector declaration is an external assumption that must be proved for native input; it is not certified by a Boolean flag. The script is a reference layer, not a replacement for native basis construction or higher-loop evaluation.

Seven exact control groups cover true ambiguity, boundaries, torsion, necessary earlier corrections, genuine obstruction and invalid input. An independent SymPy check after a nontrivial unimodular coordinate change verifies the reported ranks and that normalization removes only boundaries while preserving a genuine mixing coefficient `5/13`.

## 5. Reproduction

Use Python 3.12, the pinned packages in `requirements.txt`, and a C++17 compiler for native finite-colour evaluation. `finite_completion.py` and `replay_j24_completion_directions.py` require only the standard library.

From the repository root, restore the previous audit's allowlisted historical source tree:

```sh
python algorithms/quantum_ring_strict_audit_20261204/restore_sources.py --git-repository .
```

The local Git object database must contain the historical source commit below. The prior restorer also offers `--download`, with byte-count, SHA-256 and Git-blob validation. No unlisted historical directory is required.

From this package directory:

```sh
python verify_package.py
python finite_completion.py --self-test --output finite_completion_validation.json
python finite_completion.py finite_completion_example.json
python independent_solver_review.py
python replay_j24_completion_directions.py
python replay_j24_last_slice.py --source-root ../quantum_ring_strict_audit_20261204/certificate_audit/repo --source-manifest ../quantum_ring_strict_audit_20261204/certificate_audit/source_manifest.json --verify-only
python replay_j24_last_slice.py --source-root ../quantum_ring_strict_audit_20261204/certificate_audit/repo --source-manifest ../quantum_ring_strict_audit_20261204/certificate_audit/source_manifest.json --first-correction --verify-only
python replay_j24_protected_span.py --source-root ../quantum_ring_strict_audit_20261204/certificate_audit/repo --source-manifest ../quantum_ring_strict_audit_20261204/certificate_audit/source_manifest.json
```

Omit `--verify-only` to regenerate the corresponding native source/rank search. Add `--rebuild` to the protected-span replay to regenerate the product recipes. Runtime and serialization details are not algebraic invariants. Exact matrices, polynomials and specified determinant identities are the mathematical checks.

## 6. Provenance and scope

- Manuscript: [dce551d92bb68944579064e256fbc07a797deca6](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex).
- Results repository inspected at [69ef46a7cfc787723a84c9de6b02b921dd3ddb5b](https://github.com/lbotao399-stack/quantum-lifts-results/commit/69ef46a7cfc787723a84c9de6b02b921dd3ddb5b).
- Native source pin: [9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9](https://github.com/lbotao399-stack/quantum-lifts-results/tree/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9), using the preceding audit's allowlisted manifest.
- Prior strict audit: [9feaf50ab2757154874542bf1ad8d7e0a49ed1c3](https://github.com/lbotao399-stack/quantum-lifts-results/tree/9feaf50ab2757154874542bf1ad8d7e0a49ed1c3/algorithms/quantum_ring_strict_audit_20261204).

The primary-source review separates established operator-bundle results from proposals for this project. In particular, N=4 half-BPS primary bundles are known to be flat; no flatness or curvature result for the full fortuitous sector is asserted here. No new physical correlator, nonperturbative duality dictionary, full SO/Sp product census, or additional primitive family is computed.

The work strengthens the completion-identification prerequisite for L-F05 and preserves the F-A03 rule retaining homogeneous freedom. The complete gate conditions are not met by this contribution, and **no score change** is made.
