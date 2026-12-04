# Independent proof review: the j24 first-correction protected span

Date: 2026-12-04. Scope: proof structure and source-code review; numerical execution and receipts are maintained by the j24 completion task.

## 1. What the imported 129 polynomials prove

The input `native_inputs/j24_completion_129.json.gz` contains rationally reconstructed integer polynomials from the native reversal-cover calculation. `replay_j24_completion_directions.py` independently verifies exact formal Q0 closure, three raising identities, and an exact Cartan-polynomial minor of rank 129.

The generating source `reversal_classify.py` constructs kernels of Q0 in the formal multitrace cover, split by unordered per-trace Taylor/theta degrees. It reconstructs selected kernel vectors over the integers and verifies Q0 closure. It does **not** construct explicit graviton factorizations of those vectors. Its naming of the result as "monotone" cannot substitute for an explicit factorization or an applicable independently proved stable-cohomology theorem.

The independent replay therefore establishes a 129-dimensional classical lower bound with injective Cartan image on that span. By itself it does not prove that every vector has a closed quantum completion: Cartan visibility rules out certain incoming images under the manuscript's theorem, not an arbitrary outgoing obstruction.

## 2. The constructive protected-product certificate closes this gap

The separately executed `sp3_omega_products.run` uses target native weight `(2,2,4,1,1)`, length 8, rank 3, and maximum trace power 6. Its generator specifications describe:

- a graded-symmetrized defining trace of scalar first derivatives of the superfield and the two possible odd spacetime first derivatives;
- external theta derivatives, each used at most once;
- external spacetime Taylor derivatives.

These are components and descendants of the manuscript's single-graviton representatives `Tr(dC)^k`. The code only uses even powers 2, 4, and 6. For a rank lower bound, it does not need to prove that this finite generator list exhausts every possible graviton.

The independent routine `sp3_omega_product_replay.trace_factor` expands the graded trace symmetrization literally and then applies the external derivatives. Its checks establish exact Q0 closure and the stated raising action on every factor. Its `diagonal` routine restricts the actual trace expansion to diagonal variables and compares it with the generator's Cartan polynomial. `product_coordinates` independently recomputes Cartan products by set partitions of factors among three Cartan slots, including fermionic permutation signs and the defining-trace factor of two. It then computes the determinant of the resulting integer matrix.

This proves that a nonzero 129 by 129 minor in the resulting receipt comes from **actual protected-product polynomials**, not merely an arbitrary solution of the classical Ward equation. Fresh checks of literal Q1 closure of the used factors strengthen the match to the full native differential. Higher Qn on these factors vanish by the missing-flavour degree bounds; each target flavour count is at most one for the second and third flavours, whereas Qn removes n of each flavour.

## 3. Exact spanning argument

For the first-correction slice `(4,1,1;2,2)_8`, combine:

1. the independent full finite-colour upper-bound calculation,
   `4678 - 2591 - 1958 = 129`;
2. 129 actual protected-product classes with a nonzero Cartan determinant.

Cartan restriction annihilates Q0 boundaries, so the 129 product classes are linearly independent in classical cohomology. The upper bound then proves that they span the **entire** classical cohomology of this slice. Consequently every one of the imported 129 classes is a linear combination of actual protected-product classes, up to a Q0 boundary. No stable-cohomology identification is needed for this argument.

Replace the factors' ordinary multiplication by the manuscript's marked product. The all-order product theorem supplies a full Q-closed completion of each product class. If a specified leading representative differs from that product by a Q0 boundary, adding the corresponding full Q boundary adjusts its leading representative without spoiling closure.

The highest-weight qualification is harmless but must be stated correctly. Classical product recipes are literal highest-weight polynomials because the factor raising identities were checked. For full quantum products, a symmetry-equivariant highest-weight projector supplies a highest-weight closed completion; one should not infer that an arbitrary ordered marked cochain is literally highest weight. The manuscript's equivariance gives the same full quantum product class.

## 4. Survival and completion counting

Once protected closure is established, the manuscript's Cartan-residual theorem excludes incoming maps to a nonzero linear combination of these classes. The Cartan minor detects every nonzero coefficient combination. This rules out hbar-torsion for these directions and establishes independence after multiplication by hbar.

The separately verified final slice `(3,0,0;3,3)_7` has

`476 - 267 - 209 = 0`.

It removes an independent homogeneous second-correction cohomology freedom. Later slices have negative flavour counts. Subject to these complete native slice checks, the allowed completion fibre of the j24 lower class has 129 independent homogeneous mixing parameters, and its differences are represented by protected quantum products (plus full Q boundaries).

This is a conditional description of how the numerical receipts imply the result; the publication must include the successful actual-product determinant replay and both full sector upper-bound receipts. The old imported rank metadata alone is not a replacement for them.

## 5. Required scope statement

The number **129** applies to the declared native homogeneous loop/letter/Taylor grading. It is not the dimension of every finite operator redefinition allowed merely by physical charges. All the relevant shifted slices share the same conserved physical charges. A formal scalar rescaling `(1+\hbar)\mathcal O`, if allowed by the physical source convention, changes the loop/letter assignment and lies outside this homogeneous count.

The strong conclusion available in the declared homogeneous setting is that every completion differs from the selected product-derived completion by protected-product directions. Therefore the generic quantum-monotone label of this particular lower class is insensitive to that homogeneous 129-parameter ambiguity, assuming the completed protected span and incoming theorem just described. This is a special sector result; it does not establish completion-independent quantum fortuity for arbitrary classical classes.
