# Strict certificate audit: the USp(6) relation with coefficient -112

Date: 2026-12-04 (Asia/Shanghai).

## Scope and immutable sources

This audit concerns the historical public `j=24` product certificate in `algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/` at [quantum-lifts-results commit 9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9](https://github.com/lbotao399-stack/quantum-lifts-results/tree/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633). The current main branch was separately pinned at `6534ef7caf4ddb7131a484bcefbcf8e43635e040`; the historical directory is absent from that current tree. A historical receipt is not counted as a fresh replay.

All downloaded public inputs were checked against their Git blob SHA-1, and SHA-256 hashes are listed in `certificate_audit/source_manifest.json`. Native source files were not edited. New drivers reconstruct mathematical objects or verify archived witnesses from their actual coefficients. No new SU(2) scan and no private/quarantined research was used.

The calculations retain the original Taylor-letter conventions, the original prime `1000003`, and the original normalization of the native differential. The notation `Q0`, `Q1`, `K`, `P0`, `P1`, and `omega` is inherited from the source certificate. Here `P1` denotes its highest-weight correction; the independently evaluated marked product requires the separate highest-weight comparison described below.

## Fresh checks completed

| Check | Exact result | Fresh evidence |
|---|---|---|
| Classical nilpotence | `Q0^2=0` on all 127 admissible Taylor letters with both Taylor exponents at most 3, before traces or finite-colour identities | `nilpotence_fresh_receipt.json` |
| Formal highest-weight acyclicity | 52 saturated blocks; `7760-4492-3268=0` | `formal_fresh_receipt.json` |
| Formal Ward equation | `Q0 P1 + Q1 P0=0` as a complete rational trace dictionary | `formal_fresh_receipt.json` |
| Classical USp(6) primitive | `Q0 K=P0` on all 1832 independent integer coordinates | `primitive_fresh_receipt.json` |
| Incoming first-page source | `1861-712-1149=0` over the rationals | `incoming_fresh_receipt.json` |
| Original upper omega class | Exact boundary rank 1607, outgoing rank 1081, and `2689-1607-1081=1` | `omega_fresh_receipt.json` |
| Returned rational relation | Relative coefficient `-112`; all 2689 integer residual coordinates vanish | `relative_fresh_receipt.json` |
| Complete lower cohomology and return injectivity | `7294-4336-2957=1`; returned reference pairs to 72 modulo `1000003` | `lower_fresh_receipt.json` |

Every row in this table completed successfully in this audit. The complete lower-space rank replay certifies return-map injectivity, rather than assuming it from the one-dimensional upper space.

### Why the rank statements are rational certificates

A nonzero determinant modulo `1000003` of an integer minor proves that its determinant is nonzero over the rationals. It supplies a rational rank lower bound. It does not, by itself, prove a rank equality or a rational zero.

For the formal highest-weight complex, the regenerated incoming and outgoing lower bounds sum to each complete middle-space dimension. Exact nilpotence gives the opposite inequality. Thus every one of the 52 blocks is acyclic over the rationals. The regenerated archive has identical decompressed bytes and identical JSON to the historical archive, including every pivot, minor hash, determinant, and rational correction coefficient. The compressed gzip bytes differ; no mathematical content differs.

The resulting correction has 6711 terms with denominator 135. Its full classical variation cancels all 6056 terms of `Q1 P0`. The equality is checked on the entire formal trace dictionary, not only on the coordinates chosen for solving.

For the incoming first-page source, the independent character computation gives fermion-degree dimensions `516+1345=1861`. Every entry of a `712 x 712` incoming minor and a `1149 x 1149` outgoing minor was regenerated. Their determinants are respectively 51111 and 995218 modulo `1000003`; their matrix SHA-256 hashes agree with the immutable historical witnesses. Nilpotence therefore gives the exact rational equality `1861-712-1149=0`. Higher incoming orders require spacetime Taylor exponents `(1-r,1-r)`, which are negative for every `r>=2`.

### Why the finite-colour zeros are exact

The archived primitive is a finite-colour identity. Its free-trace residual has 15704 nonzero terms and denominator 85190400; it must not be described as a zero formal polynomial. Fresh character calculations and nonzero minors produce faithful integer frames of dimensions 179 and 1653. Their minor determinants are 609983 and 139358 modulo `1000003`. Every one of the 1832 residual evaluations is an exact integer zero. Since the frame is injective over the rationals, this proves `Q0 K=P0` in the USp(6) complex.

The returned `-112` identity likewise has 12355 nonzero free-trace residual terms. Fresh evaluation on all 2689 coordinates of a character-sized integer frame gives exact zero; that frame has nonzero minor determinant 603838 modulo `1000003`. The boundary primitive has 8428 terms and denominator 441627033600. Thus the scalar `-112` is verified over the rationals. It is not reconstructed merely from the modular arithmetic `(0-672)/6`.

The native integer evaluator bounds its word evaluations before using 64-bit integers. Row multiplication switches to Python integers when the coefficient bound could overflow. These safeguards were retained. No claim depends on small floating-point residuals or modular zeros.

### Fresh proof that the upper reference class is nonzero

The upper eight-letter predecessor has exact character dimension 2559. The audit reconstructed 952 archived integer combinations of its 2624 formal highest-weight rows and verified that all their classical variations vanish as complete formal dictionaries. Their finite-colour evaluation minor has order 952 and determinant 348046 modulo `1000003`. Consequently the rational boundary rank is at most `2559-952=1607`.

The fresh boundary minor has order 1607 and determinant 624328, so the rational boundary rank is exactly 1607. The regenerated 4264-term omega representative pairs to 1 with the archived modular functional, while every selected independent boundary pairs to zero. The augmented rank is therefore at least 1608. Its complete classical variation, with 4502 free-trace terms, vanishes on all 1281 coordinates of a fresh faithful integer frame. The frame minor is 878791 modulo `1000003`.

The fresh outgoing minor has order 1081 and determinant 110010. Hence the rational cohomology dimension is exactly `2689-1607-1081=1`, and omega is a nonzero rational class. This audit does not use an unqualified modular cohomology count for that conclusion.

### Fresh lower-space completeness and return injectivity

The lower character dimensions are `642+4434+2218=7294`. The audit regenerated its 7299 formal predecessors and 7294 selected finite-colour middle rows. Every entry of the `4336 x 4336` incoming minor and `2957 x 2957` outgoing minor was rebuilt. The determinants are respectively 664923 and 345919 modulo `1000003`; both complete matrix hashes match the historical witnesses. Exact nilpotence bounds the rational lower cohomology dimension by `7294-4336-2957=1`.

The returned lowered reference has fresh upper pairing 72 modulo `1000003`, so it is not a rational boundary, by the separately certified exact upper boundary rank. The four substitutions and their reverses satisfy the required classical graded Ward identities; the root audit checks all eight operations on all 127 relevant letters, for 1016 exact open-word identities. Thus the lowered reference is a nonzero lower class, the lower dimension is exactly one, and its return map is injective. The exact upper `-112` boundary relation consequently proves the corresponding lower cohomology relation over the rationals. This chain of implications now has fresh numerical witnesses at every finite-dimensional rank step.

## What the certificate proves about a quantum product

For the same native differential and a compatible quantum product, expand the inherited symbols as

\[
Q=Q_0+\hbar Q_1+\cdots,\qquad
P=P_0+\hbar P_1+\cdots,\qquad QP=0.
\]

The verified classical identity gives

\[
P-QK=\hbar(P_1-Q_1K)+\cdots,
\]

and the first-order Ward equation gives

\[
Q_0(P_1-Q_1K)
=-Q_1P_0+Q_1Q_0K=0
\]

in the finite-colour complex. The rational transported identity, together with the one-dimensional lower cohomology and nonzero return of the lowered reference, identifies

\[
[P_1-Q_1K]=-112[\omega_{\mathrm{low}}].
\]

Here `omega_low` is the original source's lowered reference, with its original normalization. No reference class is rescaled in this audit.

The vanishing of the entire first-page incoming source and the negative-Taylor-degree exclusion remove all incoming perturbative boundaries of this lower class. A full closed product completion supplies its outgoing completion through `(P-QK)/hbar`. This is a statement in the specified perturbative holomorphic complex. Identifying it with an untwisted physical BPS operator, or with an exact finite-coupling S-duality map, still requires the manuscript's corresponding comparison hypotheses.

### Representative independence is preserved

The first-order relation does not make the quantum cohomology product ambiguous. Suppose a second primitive and a second compatible formal highest-weight correction are chosen. The vanishing incoming source makes the difference of primitives `Q0`-exact; formal highest-weight acyclicity makes the difference of corrections `Q0`-exact. Using the anticommutation of `Q0` and `Q1`, the resulting differences in `P1-Q1 K` are again `Q0`-exact. Thus the obstruction class is independent of these choices.

An arbitrary quantum lift of a classical cohomology class can differ by a positive-order quantum class. That freedom is distinct from multiplying two specified quantum cohomology classes with the specified quantum product. The calculation invalidates the assumption that its full multiplication table is obtained by an undeformed embedding of the classical multiplication table. It does not invalidate well-defined multiplication on `H(Q)`.

## The direct marked-product comparison must be stated correctly

The historical `formal_product_correction.py` solves a Ward equation. On its own, it is not an implementation of the manuscript's marked product integral. At finite rank, solving the Ward equation alone leaves a homogeneous cohomology ambiguity. The formal acyclicity computation removes that ambiguity only inside the stated formal highest-weight complex and after both constructions have the same Ward source.

The root audit independently evaluates the marked product and checks its Ward equation and all single-trace factors. Its raw marked first-order representative is not literally highest weight. Consequently the formal highest-weight acyclicity certificate must not be applied directly to that raw representative. The comparison must use its explicitly computed highest-weight projection, with the required symmetry compatibility, or exhibit a primitive in the full weight space. An explicit boundary for the projected difference supplies the needed bridge in the highest-weight sector. This audit does not silently infer a full weight-space boundary from the highest-weight dimension count.

## Normalization and limits

The pinned `q1_sp.py` explicitly absorbs the factor `1/2` in the elementary triangle differential into its overall constant. It separately implements the `1/2` in the symplectic trace-dual completeness relation. Those are different factors. Its prose saying that the overall constant is irrelevant concerns zero/nonzero lifting decisions; it is not a physical normalization dictionary to the manuscript's coupling and `i, pi` factors.

The value `-112` is exact in the inherited native convention. A consistent nonzero change of the first quantum parameter rescales a first-order coefficient and preserves its nonvanishing. The audit introduces no such change. A physical numerical comparison must provide the corresponding dictionary for both `Q1` and the marked product; calibrating only one side is insufficient.

These are fresh replays of the pinned native framework, supplemented by independent exact dictionary and rank-witness checks. They are not a census of all SO/Sp sectors. They earn no new research score merely by replaying an existing certificate. They also do not prove exact S-duality, an instanton statement, or an untwisted energy statement.

## Reproduction

Run the drivers in `certificate_audit/` with their pinned `repo/` sources restored from `source_manifest.json`. Required libraries are NumPy, SciPy, python-flint, and a C++17 compiler. Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` to keep native linear algebra resource usage explicit. The dependency order is:

1. `replay_nilpotence.py` and `replay_formal.py`.
2. `replay_primitive.py`, `replay_incoming.py`, and `replay_omega.py`.
3. `replay_relative.py`, followed by `replay_lower.py`.

The first formal run writes freshly reconstructed rows used by the later drivers; the later drivers do not replace their residual, frame, rank, or rational-identity checks by trusting that cache. Logs and machine-readable receipts record the successful exit paths and exact outputs.
