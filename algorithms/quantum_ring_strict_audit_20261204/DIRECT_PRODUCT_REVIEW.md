# Independent review of the direct one-loop marked product

Date: 2026-12-04 (Asia/Shanghai).

Reviewed implementation: `marked_product_audit.py`, functions `theta_rule`, `marked_word`, `marked`, `completed_monomial`, and `main`. The implementation was read independently against the manuscript formulas, together with the inherited definitions in `letters.py`, `words.py`, `q1_sp.py`, `q1d_sp_exact.py`, `mixed_incoming.py`, and `so7_hair_first.py`.

Manuscript: [main.tex at dce551d92bb68944579064e256fbc07a797deca6](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex). Relevant labels are `eq-sum-spinor-conventions` (144–150), `eq-2-16` and `eq-2-29` (2807–2829), `eq-2-34` (3186–3210), `eq-A-13` (4923–4925), and `eq-A-16` / `eq-A-17` (4938–4954).

## Finding

**No Berezin, Koszul, cyclic-derivative or symplectic-colour defect was found in the reviewed implementation for its stated derivative-free input domain.** It evaluates the marked one-loop contraction directly, with exact rational coefficients. It does not obtain its answer by solving the Ward equation. The independently implemented native `Q_1` is used afterward to test the output.

The reported execution completed all 1101 graviton monomials and produced a formal, coefficientwise Ward residual of zero. The quadratic control used no fitted rescaling. A subsequent check found that this ordered first coefficient is not itself highest weight; the projected comparison and its repair are recorded in Section 6. These statements establish the direct product coefficient in the existing native convention; they do not, by themselves, supply a finite-colour non-exactness certificate or an all-order duality dictionary.

## 1. Berezin derivative

The code's `S` is the sorted subset of the three odd indices carried by an existing native component `Psi_S`; `S^c` is its complement. The native superfield is the manuscript's matrix-valued superfield expanded in those components. The parity of `Psi_S` is `|S|+1` modulo two. The native derivative formula is

\[
\frac{\delta}{\delta C(\theta)}
=\sum_S(-1)^{|S|}\epsilon(S,S^c)\theta^{S^c}
\frac{\partial_L}{\partial\Psi_S}.
\]

Expanding all eight entries, using odd indices `1,2,3` as in the manuscript, gives

| `S` | Coefficient of the native component derivative |
|---|---|
| empty | `+theta_1 theta_2 theta_3` |
| `1` | `-theta_2 theta_3` |
| `2` | `+theta_1 theta_3` |
| `3` | `-theta_1 theta_2` |
| `12` | `+theta_3` |
| `13` | `-theta_2` |
| `23` | `+theta_1` |
| `123` | `-1` |

The components of `eq-A-13` are

\[
\Psi_{\varnothing}=igc,\quad
\Psi_1=\gamma^1,\quad\Psi_2=\gamma^2,\quad\Psi_3=\gamma^3,
\quad\Psi_{12}=-\beta_3,\quad\Psi_{13}=\beta_2,
\quad\Psi_{23}=-\beta_1,\quad\Psi_{123}=b/(ig).
\]

Therefore the eight coefficients give exactly

\[
\frac{\theta_1\theta_2\theta_3}{ig}\frac{\partial_L}{\partial c}
-\theta_2\theta_3\frac{\partial}{\partial\gamma^1}
+\theta_1\theta_3\frac{\partial}{\partial\gamma^2}
-\theta_1\theta_2\frac{\partial}{\partial\gamma^3}
-\theta_1\frac{\partial_L}{\partial\beta_1}
-\theta_2\frac{\partial_L}{\partial\beta_2}
-\theta_3\frac{\partial_L}{\partial\beta_3}
-ig\frac{\partial}{\partial b},
\]

which is `eq-A-16`.

In `theta_rule`, the two complements must be disjoint; otherwise the Berezin product vanishes. Their complement supplies the output superfield component. The exponent contains the two derivative signs, the two complement-permutation signs, the sign for moving the first complement past the output coefficient, the sign for moving the second complement past that coefficient and the remainder of `A`, and the final sorting of all three odd coordinates. The remainder of `A` has parity `a_parity-p_left` modulo two, as used by the implementation. Thus the final component order is exactly output field, remainder of `A`, remainder of `B`.

## 2. Component ordering and colour contraction

The `sa` and `sb` factors are the left-derivative signs for the selected occurrences in `A` and `B`. Their independent ranges are correct: the derivative of `B` is taken inside `B`, not after moving through the whole of `A`.

The remainder of a differentiated trace is rotated to the cyclic gradient. The implementation first carries distinct occurrence indices, then compares the final trace-word order with the reference order of component coefficients. `sign_order` therefore supplies the Grassmann signs for cyclic rotations, permutations of untouched traces, reversal of trace segments, and exchanging the two colour orientations. The occurrence indices are distinct; coincident physical letters do not invalidate this permutation bookkeeping.

For the existing symplectic defining-trace pairing, the projection of a matrix gradient onto the Lie algebra is the code's `(M-M^natural)/2`. There are two gradients, hence the factor `1/4`. A reversed segment acquires one minus sign for every Lie-algebra letter, and the minus sign in the projector gives the code's `(-1)^(length+1)`. Odd coefficient reversal is accounted for separately by `sign_order` and is not omitted or counted twice.

The two orientations of the colour commutator have opposite signs. For odd gradient remainders, exchanging them also changes coefficient order; `sign_order` restores the fixed reference order. Consequently the implementation realizes the structure-constant contraction with its correct graded component ordering. Reading the docstring as an ungraded commutator of Grassmann-valued matrix gradients would be misleading; the implementation's explicit permutation sign supplies the required grading.

There is no missing finite-colour loop factor in this binary one-loop operation. The selected traces from `A` and `B` are joined through the single output field; this operation has no separate closed defining-index loop. Finite-rank identities are imposed when evaluating the resulting invariant polynomial. The symplectic trace-dual factors are already present in the two projectors.

## 3. Spacetime derivatives and iterated products

For derivative-free inputs, the paper's simplex integral is exactly `1/2`; `eq-2-34` reduces to

\[
[\hbar](A\star B)
=\frac{i}{64\pi^2}\int d^3\theta\,C_X{}^{YZ}
(\partial_{+\dot a}C^X)
\partial_+{}^{\dot a}\!\left(\frac{\delta A}{\delta C^Y(\theta)}\right)
\frac{\delta B}{\delta C^Z(\theta)}.
\]

The derivative acts on **every uncontracted letter of `A`**, including letters in its untouched trace factors. The code loops over exactly that set and excludes the contracted letter. It separately differentiates the output superfield. Its two orientations have coefficients `+1,-1`, matching `epsilon^{dot+ dot-}=1` in `eq-sum-spinor-conventions`.

All input derivative counts are asserted to vanish. The generated derivatives have order one, so their native Taylor factorials are `1`. `completed_monomial` uses ordinary multiplication of the previous first correction by the new factor and adds the one-loop marked product of the classical partial product with that factor. This is the correct first-order expansion for its fixed bracketing. Each literal factor is separately checked to have zero native `Q_0` and `Q_1` action.

## 4. Explicit normalization bridge

This paragraph states a conversion under the **existing defining-trace-dual convention**; it does not redefine the fields or introduce a new normalization. Take the matrix superfield to mean `t_A C^A`, with the same invariant pairing represented by the defining trace and its dual basis. Then

\[
\operatorname{tr}(t_X[t_Y,t_Z])=iC_{XYZ},\qquad
Q_0(t_AC^A)=(t_AC^A)^2.
\]

The first identity converts the manuscript's `i C_{XYZ}/(64 pi^2)` product coefficient into `1/(64 pi^2)` times the trace-commutator contraction implemented in the code.

For `Q_1`, `eq-2-16` contains `-C_{ARD}C_{BRE}/(64 pi^2)` before the simplex integration. The two matrix commutators used by the native implementation supply precisely `-C_{ARD}C_{BRE}`. The two ordered assignments to the contracted input pair cancel the simplex factor `1/2`; the manuscript displays that cancellation explicitly in `eq-2-29`. Thus, in this common trace-dual metric and common `partial_{+dot a}` derivative convention, the native `Q_1` and native first product coefficient both equal **`64 pi^2` times the corresponding manuscript coefficient**.

The manuscript allows a general invariant form `delta_AB`; it does not globally fix it to every independently chosen defining trace. The factor above must therefore remain conditional on the stated metric identification. If the manuscript is instantiated with a different invariant-form normalization or coordinate derivative convention, its corresponding conversion must also be included. The native result and its native Ward test require no such convention change.

## 5. Execution evidence and exact arithmetic

The quadratic graviton control compares the direct contraction with the original native `Q_1` and requires the exact dictionary equality

\[
Q_0P_1=-Q_1P_0.
\]

Its nonzero coefficients have exact ratio **`1`**, as reported by the execution. The implementation neither estimates nor applies that ratio: it prints it and then asserts equality of the unscaled dictionaries.

The completed `direct_marked_receipt.json` records:

| Quantity | Exact value |
|---|---:|
| Literal single-graviton factors with `Q_0=Q_1=0` | 109 |
| Graviton monomials evaluated | 1101 |
| Classical trace monomials | 1212 |
| Direct marked first-correction trace monomials | 15122 |
| Terms of `Q_1P_0` | 6056 |
| Terms of `Q_0P_1` | 6056 |
| Terms in the full formal Ward residual | 0 |

Rational coefficients use `Fraction`. The operative accumulation paths use direct coefficient addition, `Counter.update`, and a `clean` function that removes only zero coefficients. The inherited ordinary `product` also uses direct signed addition. Negative coefficients are retained.

The reviewed initial source contained one unused assignment using `Counter + Counter()`, which would drop negative coefficients. Its result was immediately overwritten by `Counter(q0p1)` before the residual was constructed. It had no effect on any result. Removing that dead assignment is an appropriate cleanup and does not change the calculation.

## 6. Highest-weight comparison: gap and repair

The raw 15122-term first correction has 4960 terms after the first flavour raising operation, 7309 after the second, and zero after dotted-spin raising. The archived 6711-term correction is strictly highest weight. Consequently their raw difference does not lie in the highest-weight cochain complex used by the archived formal rank calculation. Applying highest-weight `H^9(Q_0)=0` to that raw difference would be invalid.

This behaviour is compatible with flavour covariance of the marked operation. A classical recipe is written in a graded-commutative polynomial algebra, while its chosen cochain realization uses ordered, bracketed marked products. Commutativity and associativity of that realization hold on full cohomology; they need not hold on cochains. A cancellation that uses permutations of factors can therefore leave a raising image on the cochain realization.

To test for an actual binary-covariance defect, the independent `check_binary_covariance.py` evaluates

\[
E\bigl([\hbar](A\star B)\bigr)
=[\hbar]\bigl((EA)\star B\bigr)
+[\hbar]\bigl(A\star(EB)\bigr)
\]

with exact rationals on 12 nonzero protected-factor pairs and one multitrace-input pair, for each of the two simple flavour roots and dotted-spin raising. All 39 residuals vanish. The multitrace-input marked correction has 1490 nonzero terms. The saved receipt is `binary_covariance_receipt.json`; the sample is a check of the implementation, while the all-order symmetry statement follows from the invariant marked-graph construction.

The required stronger recipe fact is also available: `direct_boundary/check_covariance.py` applies the raising action **before trace evaluation**, in the free graded-commutative generator algebra. The complete 1101-term recipe has zero image for both flavour roots and dotted spin. In addition, the recipe reconstruction calls `check_factor` on each of its 109 generator labels, verifying the actual trace factor's raising action against the generator action.

These facts give a structural conclusion with a precise dependency on the paper's ring theorem. Mapping the protected generators to their full quantum classes extends to an equivariant homomorphism from their free graded-commutative algebra, because the full product is associative and graded commutative on cohomology. The recipe therefore defines a highest-weight **full quantum class**. The exact extremal projector commutes with `\mathbf Q`, preserves the protected-product subspace, fixes the classical term, and acts as the identity on this highest-weight cohomology class. Thus the raw and projected full products are `\mathbf Q`-cohomologous. This argument uses a free generator identity; it does not assume that arbitrary classical trace relations survive quantum completion.

The explicit computational repair uses the unchanged native rational extremal projector:

| Quantity | Exact value |
|---|---:|
| Raw first-correction terms | 15122 |
| Projected first-correction terms | 17471 |
| Projected difference from the archived correction | 17342 |
| Terms of its saved classical primitive | 9638 |
| Primitive denominator | 408240 |
| Classical-image residual terms | 0 |
| Projected raising-image terms for all three roots | 0 |

The identity certified coefficient by coefficient is

\[
Q_0(\text{saved primitive})
=\text{highest-weight projection of }P_1^{\text{direct}}
-P_1^{\text{archived}}.
\]

The gzip certificate is `direct_boundary/direct_boundary.json.gz`, SHA-256 `7c03569c2c5bdb78650db9aa9c3096fa45b8b5ea55dcdd194c963dc764c43b11`. The verify-only replay recomputes the projection and the complete classical image without performing an image solve, and gives zero residual.

The explicit primitive is for the **projected first-order difference**. The equivalence of raw and projected **full products** is the structural result above. These statements must not be conflated into an assertion that an unprojected first-order primitive was calculated. Dividing their full product difference by `\hbar` preserves cohomological equality after localization; over regular power series only `\hbar`-torsion of the divided difference follows without an additional argument.

## Limits of this review

This is a direct one-loop check for the exact derivative-free graviton recipes at issue. It does not implement the general displaced-input product, higher-loop product kernels, or a universal ring isomorphism under S-duality. The direct formal Ward identity does not by itself show that the finite-rank residual is nonzero in cohomology; the full finite-colour primitive, boundary quotient, and incoming-source checks remain separate necessities. It also does not identify perturbative twisted cohomology with all nonperturbative physical BPS states.

Within those limits, the direct marked-product calculation provides the independent contraction check missing from an argument based only on solving the formal Ward equation.
