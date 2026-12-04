# Completion freedom of the USp(6) j=24 class

Date: 2026-12-04 (Asia/Shanghai).

## Result and scope

In the **native loop-homogeneous, flavour-highest-weight, dotted-spin-singlet sector** of the previously audited `omega_low`, its regular quantum-completion fibre has exactly **129 independent scalar parameters modulo full quantum boundaries**. Every one of these directions has an explicit protected graviton-product completion. Consequently **every completion in this specified fibre is quantum monotone under the protected-product proposal**, even though the completed quantum class is not uniquely determined by the classical class.

This is a finite-sector result in the same perturbative holomorphic complex as the preceding audit. It is not a new family of 129 BPS states, a change of physical couplings, a complete SO/Sp comparison, or a nonperturbative statement. If finite operator redefinitions are restricted only by physical charges and are allowed to violate the native loop homogeneity, additional choices such as a scalar power-series rescaling are allowed and the number 129 no longer describes the entire freedom.

The conclusion uses the manuscript's all-order marked-product derivation and pagewise Cartan-visibility theorems, together with the freshly reconstructed native witnesses below. No inference that Cartan visibility alone supplies outgoing quantum closure is used.

## 1. All allowed homogeneous correction slices

Use the manuscript's existing sector notation

\[
\lambda=(\theta_1,\theta_2,\theta_3;n_+,n_-),\qquad
\mathbf d=(1,1,1;-1,-1),
\]

where the entries count component and spacetime Taylor degrees, and the subscript counts letters. The native data store the spacetime entries first; `(1,1,5,2,2)` therefore means the manuscript sector `(5,2,2;1,1)`.

The reference has

\[
\omega_{\mathrm{low}}\in(5,2,2;1,1)_9.
\]

For a homogeneous completion its order-n coefficient belongs to the sector obtained by subtracting `n d` and `n` letters:

| Order in the completion of omega_low | Manuscript sector | Native array | Classical cochain dimension | Incoming Q0 rank | Outgoing Q0 rank | Classical H(Q0) dimension |
|---:|---|---|---:|---:|---:|---:|
| 0 | `(5,2,2;1,1)_9` | `(1,1,5,2,2)` | 7294 | 4336 | 2957 | 1 |
| 1 | `(4,1,1;2,2)_8` | `(2,2,4,1,1)` | 4678 | 2591 | 1958 | 129 |
| 2 | `(3,0,0;3,3)_7` | `(3,3,3,0,0)` | 476 | 267 | 209 | 0 |
| 3 and higher | A negative second and third component degree | — | 0 | — | — | 0 |

The order-zero row was already independently replayed in `quantum_ring_strict_audit_20261204`. Both correction rows are reconstructed afresh here. Direct substitution into the manuscript charge formulas gives, at all three orders,

\[
\begin{array}{c|c|c|c}
n & E & (R_1,R_2,R_3) & (J_L,J_R)\\\hline
0 &(9+9)/2+1+1=11 &(5,2,2)-(9-9)(1,1,1)/2=(5,2,2)&((9-9+2)/2,0)=(1,0)\\
1 &(6+8)/2+2+2=11 &(4,1,1)-(6-8)(1,1,1)/2=(5,2,2)&((6-8+4)/2,0)=(1,0)\\
2 &(3+7)/2+3+3=11 &(3,0,0)-(3-7)(1,1,1)/2=(5,2,2)&((3-7+6)/2,0)=(1,0).
\end{array}
\]

Thus the three slices have the same physical charges but different native perturbative grades. Multiplying the leading reference itself by an extra power of hbar does not obey this homogeneous coefficient rule; that is why a completely unrestricted power-series ambiguity must not be counted as 129.

## 2. Fresh finite-colour proof of the two classical dimensions

The native source is pinned to results-repository commit
`9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. The replay checks all source-file hashes before importing its code and records every imported repository module. It regenerates the complete character dimensions and integral highest-weight source rows, applies the literal classical differential, checks its square on the used rows, evaluates the resulting rational polynomials on valid Sp(3) matrices with Grassmann coefficients, and selects nonzero finite-field minors.

| Map | Fresh minor order | Prime | Fresh determinant |
|---|---:|---:|---:|
| Into `(4,1,1;2,2)_8` | 2591 | 1000003 | 412415 |
| Out of `(4,1,1;2,2)_8` | 1958 | 1000003 | 513299 |
| Into `(3,0,0;3,3)_7` | 267 | 1000003 | 55384 |
| Out of `(3,0,0;3,3)_7` | 209 | 1000003 | 393895 |

A nonzero minor gives a rational rank lower bound. Nilpotence and the complete middle-space dimension give

\[
\dim H(Q_0)\le4678-2591-1958=129,
\qquad
\dim H(Q_0)\le476-267-209=0.
\]

The first lower bound is supplied twice: by 129 independently verified integer cycles with independent exact Cartan polynomials, and by 129 newly generated actual protected-product recipes in section 3. Hence both displayed upper bounds are attained. These conclusions do not rely on imported rank booleans.

The compact witnesses retain the integral source polynomials, selected row and column indices, all evaluation seeds and coordinate choices, matrix SHA-256 hashes, and the determinant. Large dense matrices are reconstructed and are not duplicated in the repository. `--verify-only` checks the selected source polynomials' weights and all three raising equations, reapplies Q0 and Q0 squared, reconstructs every minor entry and verifies its hash and determinant without regenerating a basis or performing a rank search.

## 3. Actual protected products span all 129 directions

The pinned `sp3_omega_products.py` builder was run specifically at native weight `(2,2,4,1,1)`, length eight, rank three, using trace powers two, four and six. It enumerated 2,808 raw graviton products in 141 families and selected 129 highest-weight product polynomials with linearly independent Cartan images.

The resulting 129 recipes use 1,550 distinct graviton monomials and 295 distinct single-trace factors. Each factor is the graded-symmetrized trace of first derivatives of the superfield, with the specified external spacetime and odd derivatives: an actual component or compatible descendant of the protected graviton multiplet. The recipes are not arbitrary finite-rank solutions of a Ward equation.

The separate `sp3_omega_product_replay.py` reconstruction expands these factors as rational trace polynomials and verifies:

- Literal Q0 closure of all 295 factors.
- All 885 factor raising equations, plus highest-weight closure of every recipe in the free graded-commutative generator algebra.
- An independent exact Cartan determinant, computed by partitions of factors among the three Cartan planes rather than by the builder's recursive multiplication.
- In the present wrapper, literal Q1 closure of all 295 factors. Every factor has minimum component degree at most one, so every Qn with n at least two has a negative output component degree and vanishes.

The exact Cartan determinant is recorded in `j24_protected_cartan_replay.json`; its residues are

\[
\det=227242\pmod{1000003},\qquad
\det=361593\pmod{1000033}.
\]

The first residue alone is already a rational independence proof. The manuscript's marked-product derivation theorem now supplies an all-order closed quantum completion of every recipe. The free-generator highest-weight equations, together with the full product's symmetry-equivariance theorem, put its quantum class in the stated highest-weight sector. A raw ordered marked representative need not itself be highest weight: use the same symmetry-equivariant highest-weight projection as in the preceding strict audit to choose a highest-weight cochain representative. The projection commutes with the quantum differential and preserves the protected-product image in cohomology. No raw-representative highest-weight claim is made. Each completed product has only its order-zero and order-one terms because its leading sector has minimum component degree one. This proves outgoing closure constructively from protected factors.

Every nonzero constant linear combination of the 129 leading product classes has nonzero Cartan image. The manuscript's pagewise Cartan theorem therefore excludes incoming quantum differentials and hbar torsion for these combinations. Their quantum classes remain independent.

An additional standalone standard-library replay verifies the originally supplied 129 polynomials, without loading the native runtime. It checks 516 literal integer closure/raising equations and expands 16,062 labelled Cartan monomials. Its selected 129-by-129 minor has determinant 669754 modulo 1000003. This independent check uses the compact input `native_inputs/j24_completion_129.json.gz` and retains the original ZIP and original JSON SHA-256 values.

## 4. Exact classification of the completion fibre

Fix the actual protected polynomial P of the earlier j24 audit and its classical primitive K. Retain the established normalization

\[
\widehat F=-\frac{P-\mathbf QK}{112\hbar},\qquad
[P]_{\mathbf Q}=-112\hbar[\widehat F]_{\mathbf Q}.
\]

Consider any other native homogeneous quantum completion of the same classical cohomology class. Subtract a full quantum boundary to align its leading representative with the leading representative of `Fhat`. Its difference then starts at order one. The first coefficient is Q0-closed in `(4,1,1;2,2)_8`.

Section 3 supplies a basis of this classical cohomology by leading terms of the 129 protected quantum products. Subtract the corresponding hbar-weighted linear combination of their full completions, and subtract hbar times a quantum boundary to remove the remaining classical-exact first coefficient. The remaining difference starts at order two and is Q0-closed in `(3,0,0;3,3)_7`.

That last classical cohomology is zero by section 2, so the second coefficient is a Q0 boundary. Its primitive has the same component degree `(3,0,0)`; every positive-order quantum differential on that primitive vanishes by negative component degree. Thus subtracting its hbar-squared full quantum boundary removes the difference completely. No order three coefficient is admissible.

Therefore the possible completed quantum classes are precisely the reference class plus hbar times an arbitrary constant linear combination of the 129 specified protected product classes. Their independence proved above makes the scalar parameterization injective. The parameter space is affine: a reference completion chooses its origin, and the classical class alone does not.

This proves simultaneously:

1. The quantum class is **not unique**: there are exactly 129 independent homogeneous mixing parameters in this specified sector.
2. Its quantum fortuity label **is independent of those choices here**: the reference and every difference belong to the generic protected-product image.
3. The number 129 counts operator-completion choices, not additional independent BPS states.

The argument uses the highest-weight setting already audited. Allowing other weight components or abandoning native loop homogeneity enlarges the input problem and is outside this finite count.

## 5. Primitive dependence is weaker, and vanishes here already over regular series

For fixed P, replacing K by another classical primitive gives

\[
\widehat F'-\widehat F
=\frac{\mathbf Q(K'-K)}{112\hbar},
\qquad
\hbar[\widehat F'-\widehat F]_{\mathbf Q}=0.
\]

Consequently the generic class is independent of K for every such choice. In a general regular complex the difference can be hbar torsion.

The present native highest-weight primitive sector is stronger. It is exactly the previously certified incoming source `(6,3,3;0,0)_9`, whose cohomology is

\[
1861-712-1149=0.
\]

Thus `K'-K=Q0Y` for a regular classical cochain Y. Nilpotence gives the full regular boundary identity

\[
\begin{aligned}
\widehat F'-\widehat F
&=\frac{\mathbf Q Q_0Y}{112\hbar}\\
&=-\mathbf Q\left(\frac{(\mathbf Q-Q_0)Y}{112\hbar}\right).
\end{aligned}
\]

The primitive on the final line is regular because `Q-Q0` is divisible by hbar. Therefore the audited K ambiguity changes no regular quantum class. The 129 genuine completion choices are **not** primitive choices.

If P is replaced by `P+Q B`, adjust the classical primitive to `K+B0`. The resulting change is

\[
-\mathbf Q\left(\frac{B-B_0}{112\hbar}\right),
\]

also a regular boundary. Thus a cohomologous product prescription on fixed quantum inputs is harmless. Changing the quantum classes of the protected factors is a separate operation and must not be identified with this boundary freedom.

## 6. Complete relative fixing in this sector

The product condition

\[
\boxed{-112\hbar[\mathcal O]_{\mathbf Q}=[P]_{\mathbf Q}}
\]

selects the reference completion. In generic cohomology uniqueness follows immediately by dividing by hbar. In the restricted regular completion fibre just classified, any difference is hbar times a combination of the 129 protected products and has no hbar torsion. Hence the same condition selects a unique **regular quantum class** in this fibre as well.

This is a complete fixing relative to the already specified actual product P, its protected factors and normalization. It does not manufacture an intrinsic product prescription from a classical class.

This release determines that class by the existing all-order product prescription and proves uniqueness; it does not tabulate all higher trace coefficients of the reference `Fhat`. In particular, the earlier direct marked replay evaluated P1, whereas a fully expanded numerical reference would additionally require P2 and P3 (and the corresponding Q2 K and Q3 K terms). Likewise the 129 protected completions are specified by exact graviton-product recipes and the established marked-product operation; the present rank proof does not require expanding all their first quantum corrections. These are representation/evaluation tasks, not undetermined completion parameters once the prescription has been fixed.

An equivalent finite coordinate fixing uses the 129 independent Cartan functionals on the first correction: require that their values agree with the chosen reference completion. Their injectivity removes all 129 mixing parameters. The last correction has zero classical cohomology, so only full quantum-boundary freedom remains. A literal cochain representative additionally requires a declared complement to the full boundary space; this last choice has no cohomological content.

## 7. General lesson for quantum fortuity

For a fixed actual quantum class the protected-product membership question is unambiguous. A classical class specifies an affine family of quantum classes. Its image in the fortuitous quotient is an affine family as well.

All completions have the same quotient coset precisely when every allowed completion difference lies in the protected-product subspace. If one completion is monotone, all completions are monotone precisely under that same inclusion. If the initial coset is nonzero, equality of the binary labels is weaker than equality of the quotient cosets: a whole affine family can avoid zero while its quotient coset varies.

The j24 fibre obeys the strong inclusion by the explicit 129-product saturation calculation above. This is additional nontrivial evidence for the proposed classification: it was not obtained by choosing a completion to force a desired duality answer.

## Reproduction and publishable files

Use the previous strict audit's `restore_sources.py` to restore its immutable allowlisted tree. Set `--source-root` to that audit's `certificate_audit/repo` and `--source-manifest` to its `certificate_audit/source_manifest.json`.

```sh
python replay_j24_completion_directions.py
python replay_j24_last_slice.py --source-root PATH --source-manifest MANIFEST
python replay_j24_last_slice.py --source-root PATH --source-manifest MANIFEST --first-correction
python replay_j24_last_slice.py --source-root PATH --source-manifest MANIFEST --verify-only
python replay_j24_last_slice.py --source-root PATH --source-manifest MANIFEST --first-correction --verify-only
python replay_j24_protected_span.py --source-root PATH --source-manifest MANIFEST --rebuild
```

Publish this note, the three replay scripts, both correction-slice receipts, all four compact minor witnesses, both compact-replay receipts, the protected product recipes and both protected-span receipts, the standalone direction receipt and its 29-KB native input. `native_inputs/j24_imported_rank_metadata.json` is provenance only and is explicitly labelled as imported; the freshly reconstructed receipts supply the new rank proof. Temporary shared libraries and work directories are not deliverables.
