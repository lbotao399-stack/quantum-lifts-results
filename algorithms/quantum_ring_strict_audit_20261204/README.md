# Strict quantum-ring audit and quantum fortuity proposal

Date: 2026-12-04 (Asia/Shanghai).

## Result

**The j=24 hidden quantum-product mechanism survives the strict audit. It does not refute the quantum BPS ring theorem.** The current manuscript already allows a classical exact relation to acquire a nonzero quantum remainder. The present work independently evaluates the marked first product, reconstructs an explicit boundary linking it to the historical calculation, and replays the essential finite-colour certificates. It also repairs a missing highest-weight step in the informal identification of a Ward-equation solution with an ordered marked product.

The audited manuscript is [main.tex at dce551d92bb68944579064e256fbc07a797deca6](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex). The results-repository starting snapshot is `6534ef7caf4ddb7131a484bcefbcf8e43635e040`. Historical native sources are pinned to [9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9](https://github.com/lbotao399-stack/quantum-lifts-results/tree/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633).

The user-supplied archive is `so_sp_j24_verification_2026-12-03.zip`, 2,166,653 bytes, SHA-256 `17f3d66130d98421fdb4111d023e89558d08f928623ecaf420b87f1a4038732f`. Its core relation was already in the historical repository; the direct marked evaluation and explicit projected boundary below are new verification artifacts, not a newly discovered class or lift. The attachment's 141 payload hashes and 58 bundled historical source hashes were rechecked. Its 171 unbundled manifest entries are not represented as files present in the ZIP.

## 1. What was actually recalculated

| Calculation | Fresh result | Evidence |
|---|---|---|
| Native nilpotence before trace relations | Exact Q0 squared zero on 127 relevant open letters | `certificate_audit/nilpotence_fresh_receipt.json` |
| Lowering and return maps | 8 odd operators, 127 letters each, all 1,016 open-word anticommutators zero | `chain_map_receipt.json` |
| Protected factors of the j24 polynomial | All 109 factors have literal Q0=Q1=0 | `graviton_factor_receipt.json` |
| Direct marked first correction | 1,101 graviton monomials; 1,212 classical terms; 15,122 first-order terms, denominator 810 | `direct_marked_receipt.json` |
| Direct Ward identity | Q0 of the marked correction equals minus Q1P0, including all 6,056 nonzero coefficients | `direct_marked_polynomials.json.gz` |
| Full formal highest-weight acyclicity | All 52 blocks rebuilt; 7,760−4,492−3,268=0 | `certificate_audit/formal_fresh_receipt.json` |
| Explicit bridge to the archived correction | 9,638-term primitive, denominator 408,240; its Q0 image is exactly the 17,342-term projected difference | `direct_boundary/direct_boundary.json.gz` |
| Independent no-solve bridge replay | Projection recomputed and every rational trace coefficient checked; residual zero | `direct_boundary/replay_receipt.json` |
| Finite-rank classical primitive | Q0K=P0 in all 1,832 exact integer coordinates; faithful frame minors 609983 and 139358 modulo 1,000,003 | `certificate_audit/primitive_fresh_receipt.json` |
| Returned relative coefficient | −112 in all 2,689 exact integer coordinates; faithful frame determinant 603838 modulo 1,000,003 | `certificate_audit/relative_fresh_receipt.json` |
| Upper reference non-exactness | Boundary rank 1,607, augmented rank 1,608, outgoing rank 1,081, cohomology dimension 1 over Q | `certificate_audit/omega_fresh_receipt.json` |
| Complete lower space and return injectivity | 7,294−4,336−2,957=1; both full minor matrices rebuilt; returned reference has nonzero upper pairing 72 modulo 1,000,003 | `certificate_audit/lower_fresh_receipt.json` |
| Incoming first-obstruction source | 1,861−712−1,149=0; both nonzero minors regenerated | `certificate_audit/incoming_fresh_receipt.json` |

All rows completed successfully. The lower reference space and its return-map injectivity are documented in [CERTIFICATE_AUDIT.md](CERTIFICATE_AUDIT.md). Modular nonzero minors provide rational lower-rank bounds. Exact character dimensions, explicit rational closed vectors, and Q0 squared zero supply the upper bounds. Finite-colour zero identities are evaluated over the integers in character-dimension-saturated frames; they are not inferred from modular zeros.

The first-product calculation uses the derivative-free specialization of manuscript `eq-2-34`, including the Berezin signs in `eq-A-16`, the two defining-trace-dual symplectic projections, and the derivative of **every uncontracted field in the left input**. It does not solve the Ward equation to obtain the direct correction. The quadratic manuscript example gives exact relative factor 1 against the existing native Q1; no fitted rescaling was applied. See [DIRECT_PRODUCT_REVIEW.md](DIRECT_PRODUCT_REVIEW.md) for the convention bridge and its invariant-metric condition. The displayed −112 remains in the historical native convention.

## 2. The highest-weight issue found and repaired

The raw ordered marked correction is not a literal flavour highest-weight cochain. Its raising-image term counts are

```text
flavour E1: 4,960; flavour E2: 7,309; dotted-spin raising: 0.
```

The archived 7,760-dimensional formal space is a **highest-weight** space. Its zero cohomology alone cannot prove that the raw marked correction and the archived correction differ by a formal boundary. The initial attempt to make that inference was rejected by an exact coefficient check and is preserved in `direct_boundary/raw_hw_attempt.log`.

The repair is explicit:

```text
raw marked correction                       15,122 terms
native exact highest-weight projection      17,471 terms
archived highest-weight Ward solution        6,711 terms
projected difference                        17,342 terms
explicit length-eight primitive              9,638 terms
Q0(primitive) minus projected difference          0 terms
```

The complete 1,101-monomial recipe is highest-weight in the free graded-commutative generator polynomial algebra, before any trace evaluation. All used factors have the correct exact raising action. Binary marked-product covariance was additionally checked on nonzero pairs and a multitrace left input.

By the manuscript's all-order associativity, graded commutativity and symmetry Ward identities, evaluation of this free generator algebra into quantum cohomology is an equivariant algebra map. Its quantum product class is therefore highest-weight, and the exact projector acts as the identity on that class. Thus the raw and projected **full quantum product classes** agree under those theorems. After inverting hbar, their divided remainder classes agree as well. This structural statement is distinct from the explicit first-order boundary calculation, which proves the projected comparison only. No uncalculated raw first-order boundary is claimed.

## 3. Exact consequence and survival

Use the manuscript's Q0, full differential, product and formal parameter, and the archived P0, P1, K and omega_low. The projected product has the same P0 as the original recipe. The first exactness equations are

```text
Q0 K = P0,
[P1 − Q1 K] in H(Q0) = −112 [omega_low].
```

The first nontrivial primitive equation would require this latter class to vanish, after allowing every admissible change of the leading primitive. The fresh incoming-source computation gives 1,861−712−1,149=0. All higher incoming maps to the lower class require Taylor orders (1−r,1−r), which are negative for r≥2.

The product theorem supplies an all-order closed product P. Hence

\[
\widehat F=-\frac{P-\mathbf QK}{112\hbar},\qquad
\mathbf Q\widehat F=0,\qquad
[P]_{\mathbf Q}=-112\hbar[\widehat F]_{\mathbf Q}.
\]

The coefficientwise division is regular because Q0K=P0. The nonzero leading reference and exclusion of incoming maps establish a nonzero generic perturbative class. This is a classically fortuitous leading direction absorbed by the actual protected-product image after localization. On the SO7 side the historical P0 is a nonzero Cartan-invisible classical monotone; that earlier SO non-exactness certificate is not rerun in this directory. Under the fixed protected-generator duality dictionary the selected quantum line is product-monotone on both sides.

This result supplies no instanton matrix element, no new full SO7 j24 census, and no proof of the global physical S-duality dictionary. It does not establish equality of all SO/Sp product tables. The [prior coverage audit](../quantum_monotone_audit_20261204/README.md) retains its explicit missing-sector and conditional-input qualifications.

## 4. Which manuscript claims survive, and which interpretation fails

The detailed label-by-label review is [THEOREM_AUDIT.md](THEOREM_AUDIT.md).

| Claim | Verdict |
|---|---|
| Multiplication is well-defined on full quantum cohomology | Retained: replacing a factor by a full Q boundary changes the product by a full Q boundary. |
| Associativity, graded commutativity, unit | Retained under the manuscript's stated quantum master equation and graph identities. |
| The page multiplication is induced by leading classical products; the obstruction maps are derivations | Retained. It does not determine multiplicative extensions in the full ring. |
| Each chosen graviton polynomial has a closed all-order completion | Retained. Closure does not assert non-exactness or independence from every classical polynomial presentation. |
| Survivor dimensions are obtained by successive kernels modulo images | Retained. This does not give a canonical ring embedding or an unchanged multiplication table. |
| Every classical exact relation persists for chosen quantum products | False additional interpretation; already excluded by current manuscript `eq-product-classical-relation`. |
| The archived highest-weight Ward solution automatically equals the raw ordered marked correction modulo a formal boundary | Incomplete argument without the highest-weight step; repaired as in section 2. |

Current manuscript source lines 4876–4884 already give the general exact relation

\[
A_0B_0=Q_0X_0,\qquad
A\star B-\mathbf QX_0=\hbar\mathcal O,\qquad
[A\star B]_{\mathbf Q}=\hbar[\mathcal O]_{\mathbf Q}.
\]

Therefore this audit warrants no retraction of an audited ring theorem. It does require withdrawing any extra claim that every classical polynomial relation must survive unchanged. A complete differential computation need not be replaced because of a multiplicative extension. A full quantum multiplication/classification implementation must retain actual product coefficients and must not discard a product just because its classical class is zero.

## 5. Quantum fortuity proposal

[QUANTUM_FORTUITY_PROPOSAL.md](QUANTUM_FORTUITY_PROPOSAL.md) gives the precise definition and qualifications. At fixed complete physical charges, use full generic quantum cohomology over the existing coefficient field with hbar inverted. Quantum monotones are the image of all actual products of the fixed full protected half-BPS multiplets and compatible descendants. Quantum fortuity is the vector quotient by this image. Equivalently, work in regular cohomology, remove hbar-torsion, and saturate the actual product image by powers of hbar.

Membership of a specified nonzero quantum class is unique. A canonical decomposition into a monotone vector and a pure fortuitous vector requires additional structure. The quotient is a module over the monotone subalgebra, generally not a quotient ring. A finite exact rank test requires complete native incoming/outgoing matrices, all product columns, and a termination/completeness proof; arbitrary all-order formal input is not given an automatic finite decision procedure.

Exact S-duality preserving the operator product and the intrinsic protected multiplet space preserves this definition. That is a covariance theorem under the duality hypotheses, not independent evidence that every dataset already matches. Equivalence to the rank-covering definition is a separate open compatibility problem.

## 6. Replay

Use Python 3.12, a C++ compiler, and `requirements.txt`. Restore the selective public source tree using either method:

```bash
python restore_sources.py --git-repository /path/to/quantum-lifts-results
python restore_sources.py --check-only
```

The supplied Git repository must contain commit `9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. Alternatively, `python restore_sources.py --download` obtains the same allowlisted paths from the immutable public raw URLs. Every file is checked against its byte count, SHA-256 and Git blob SHA-1. Only paths in `certificate_audit/source_manifest.json` are restored; no unlisted historical directory is examined.

Run the expensive native checks sequentially:

```bash
python certificate_audit/replay_nilpotence.py
python check_chain_maps.py
python certificate_audit/replay_formal.py
python marked_product_audit.py
python direct_boundary/prove_direct_boundary.py --project-highest-weight
python direct_boundary/prove_direct_boundary.py --verify-only
python certificate_audit/replay_primitive.py
python certificate_audit/replay_relative.py
python certificate_audit/replay_incoming.py
python certificate_audit/replay_omega.py
python certificate_audit/replay_lower.py
python direct_boundary/check_covariance.py
python check_binary_covariance.py
```

The explicit saved bridge can be checked with `--verify-only` without the rational image solve. Pickle files generated by these scripts are local intermediates from this run and are not published. The exported rational JSON/gzip certificates are the durable algebraic evidence. Timings, caches and compressed serialization details do not define equality of rational polynomials.

No new primitive family, prospective duality prediction, instanton result, score increment, or completed research gate is claimed. L-F05 and L-F06 remain open.
