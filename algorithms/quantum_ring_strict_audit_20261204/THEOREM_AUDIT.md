# Classical exactness and quantum products: strict theorem audit

Date: 2026-12-04 (Asia/Shanghai).

## Notation and sources

The notation is that of the manuscript: `Q_0` is the classical differential; `\mathbf Q=Q_0+\hbar Q_1+\hbar^2Q_2+\cdots` is the full perturbative differential; `\star` is its marked product; `\mathrm{BPS}_{\hbar^r}` is the successive obstruction-page space; `n_+,n_-` are the existing Taylor derivative counts. Cohomology without inversion of `\hbar` is taken over `\mathbb C[[\hbar]]`. Inverting `\hbar` means extension to `\mathbb C((\hbar))`; these two cohomologies must not be identified when torsion is present. The symbols `P_0,P_1,K,\omega_{\mathrm{low}}` below are the existing symbols of the archived `bmn_633` calculation.

Primary manuscript: [All-loop-holomorphic-kernels, main.tex](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex), current observed `main` commit **`dce551d92bb68944579064e256fbc07a797deca6`**, `main.tex` blob **`ffa0f071313c32d7dd05d53165c4a2b81ee61b29`**, 5457 source lines. The older manuscript cited by the historical calculation is [commit `dcab65c7d758aef018b61e0b71ce398dca20c4d4`](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex). Its line numbers are different. All source positions below refer to the current observed commit.

Results repository snapshot used for workflow and interpretation: **`6534ef7caf4ddb7131a484bcefbcf8e43635e040`**. The applicable unified workflow distinguishes formal perturbative claims from physical and nonperturbative statements, and awards no research points for documentation or baseline replay. This audit supplies no new lift census and changes no gate status.

## Verdict

**No theorem listed below is refuted by the possibility that a classically exact product becomes a nonzero quantum product. The current manuscript already states that possibility explicitly in `eq-product-classical-relation`, lines 4876–4884.**

The false additional assertion would be that completion defines a canonical ring embedding of the classical BPS ring into the full quantum BPS ring, or that every classical relation is an exact full quantum relation. Neither assertion follows from the ring theorem, the page-product theorem, or the multi-graviton completion theorem. In the current text, the operator-mixing theorem expressly excludes the first assertion and the classical-relation paragraph excludes the second.

The audit checks the logical compatibility of these claims and their displayed algebraic proofs. It does not independently reconstruct every marked graph kernel or certify the physical comparison of twisting and quantization. Numerical status of the particular `j=24` result belongs to the accompanying certificate audit.

## 1. The exact calculation behind a deformed relation

Let the manuscript's full closed operators satisfy

\[
\mathbf QA=\mathbf QB=0,\qquad A_0B_0=Q_0X_0,
\qquad A\star B=\mathcal O_0+\hbar\mathcal O_1+\hbar^2\mathcal O_2+\cdots.
\]

The coefficients in `eq-2-33`, lines 3020–3028, are

\[
\begin{aligned}
\mathcal O_0={}&A_0B_0,\\
\mathcal O_1={}&A_1B_0+A_0B_1+\{\mathcal I,A_0,B_0\}^{\gamma,0},\\
\mathcal O_2={}&A_2B_0+A_1B_1+A_0B_2
+\{\mathcal I,A_1,B_0\}^{\gamma,0}
+\{\mathcal I,A_0,B_1\}^{\gamma,0}
+\frac12\{\mathcal I,\mathcal I,A_0,B_0\}^{\gamma,0}.
\end{aligned}
\]

Consequently,

\[
\begin{aligned}
A\star B-\mathbf QX_0
={}&(A_0B_0-Q_0X_0)\\
&+\hbar(\mathcal O_1-Q_1X_0)
+\hbar^2(\mathcal O_2-Q_2X_0)+\cdots\\
={}&\hbar\mathcal O,\qquad
0=\mathbf Q(A\star B-\mathbf QX_0)=\hbar\mathbf Q\mathcal O.
\end{aligned}
\]

The local-operator cochain module has no `\hbar` torsion, so `\mathbf Q\mathcal O=0`. Passing to cohomology gives the manuscript's identity

\[
[A\star B]_{\mathbf Q}=\hbar[\mathcal O]_{\mathbf Q}.
\]

It vanishes precisely when `\hbar[\mathcal O]_{\mathbf Q}=0`. Over the Laurent field this is equivalent to `[\mathcal O]_{\mathbf Q}=0`; over formal power series a nonzero torsion class can also give zero after multiplication by `\hbar`.

The primitive equations are a separate system. A regular primitive with the selected leading term requires

\[
\begin{aligned}
Q_0X_0&=\mathcal O_0,\\
Q_0X_1&=\mathcal O_1-Q_1X_0,\\
Q_0X_2&=\mathcal O_2-Q_1X_1-Q_2X_0,\\
Q_0X_s&=\mathcal O_s-\sum_{j=1}^{s}Q_jX_{s-j}.
\end{aligned}
\]

The first right-hand side is closed because

\[
Q_0(\mathcal O_1-Q_1X_0)
=-Q_1\mathcal O_0+Q_1Q_0X_0=0.
\]

A nonzero class of `\mathcal O_1-Q_1X_0` in `H(Q_0)` obstructs the selected leading primitive. To obstruct **every** leading primitive, one must also allow `X_0` to change by every `Q_0`-closed operator of the same charges: the obstruction changes by its `-Q_1` image. This is the incoming `d_1` ambiguity. To prove non-exactness after inverting `\hbar`, every possible Laurent primitive, equivalently every allowed higher incoming obstruction, must be excluded. A single nonzero unquotiented residual is insufficient.

## 2. Theorem-by-theorem findings

| Current source | Actual claim | Audit result |
|---|---|---|
| `thm-leibniz-rule`, 2952–2998; `eq-chain`, `eq-representatives` | Full `\mathbf Q` is a derivation of `\star`; changing a full cocycle by a full boundary preserves its product class. | **Unaffected.** This involves full boundaries, not arbitrary changes with the same classical leading class. |
| `b-00513`, 3036–3124; `eq-ring-common-root-homotopy` | Associative, graded-commutative, unital multiplication on `H(\mathbf Q)`. | **Unaffected.** The associator and commutator are full boundaries. No rigidity of classical relations is used. |
| `b-00106(iii)`, 361–365; `eq-2-77`, `eq-2-78`, 4771–4792 | Ordinary leading products descend to every obstruction page; every `d_r` is a derivation. | **Unaffected.** These statements concern page multiplication. They do not reconstruct higher product coefficients. |
| `b-00630`, 4274–4304 | Each chosen iterated product of single-graviton representatives has a finite, fully closed completion. | **Unaffected.** Existence and closure do not imply non-exactness, uniqueness of completion, or invariance under changing the classical polynomial presentation. |
| `the-graviton-part-of-the-cohomology`, 4306–4307 | Graviton polynomials have completions; the quantum class is independent of bracketing and obeys graded permutation signs. | **Correct with its stated scope.** Add one sentence excluding an inference of independence under arbitrary classical polynomial relations. |
| `prop-ch8-transfer-validity`, 4449–4581 | Successive homotopy transfer; division of the transferred differential by `\hbar`; torsion and localization are distinguished. | **Unaffected.** The text already identifies which torsion is removed. A full product is not determined by the transferred leading differential. |
| `prop-ch9-subspace-certificate`, 4652–4687 | Choice-independent subquotients and obstruction certificates with all homogeneous corrections retained. | **Unaffected.** These are linear differential and quotient claims. The first residual must still be tested in the full stated quotient. |
| `cor-ch9-fortuitous-bound`, 4689–4713 | Total outgoing lift rank is bounded by the classical fortuitous quotient; incoming maps may kill monotone targets. | **Unaffected.** Its proof needs all-order closed completions, not an injective completion map or undeformed product relations. The `F^k` in this theorem remains the classical quotient. |
| `prop-cartan-image-vanishing`, 4794–4803 | All induced perturbative images in the stated multi-trace complex restrict to zero on the Cartan. | **Not contradicted.** Its discriminant argument uses page products and closed completions. It does not identify the kernel of Cartan restriction with the fortuitous quotient. |
| `product-uniqueness-ch9-p01`, 4805–4874 | Completion freedom, transport under redefinitions, and criterion for two product prescriptions to induce the same cohomology multiplication. | **Directly resolves the concern.** Same classical leading term does not mean same full quantum class. |
| `eq-product-classical-relation`, 4876–4884 | A classical exact relation can become `\hbar` times a quantum class. | **Already present and algebraically correct.** The particular coefficient and nonvanishing require a separate calculation. |

### Well-defined multiplication remains well-defined

For closed `A,B`, the displayed identity in `eq-representatives` is

\[
\begin{aligned}
&(A+\mathbf QX)\star(B+\mathbf QY)-A\star B\\
&\quad=\mathbf Q\bigl(X\star B+(-1)^{|A|}A\star Y+X\star\mathbf QY\bigr).
\end{aligned}
\]

This is exactly independence of representatives **of fixed quantum classes**. By contrast, `A+\hbar Z`, with `\mathbf QZ=0`, represents the same full class as `A` only if `\hbar[Z]_{\mathbf Q}=0`. Otherwise it is a different quantum operator with the same classical limit. Its changed product is the expected product of a different class, not an ambiguity of the quotient ring.

For associativity, the current proof uses the common-root homotopy and the following signs, with `A,B,D` closed:

\[
\begin{aligned}
[(A\star B)\star D]_{\mathbf Q}
&=(-1)^{(|A|+|B|)|D|}[D\star(A\star B)]_{\mathbf Q}\\
&=(-1)^{|B||D|}[A\star(D\star B)]_{\mathbf Q}\\
&=[A\star(B\star D)]_{\mathbf Q}.
\end{aligned}
\]

The signs cancel as stated. A classical relation does not occur in this argument.

## 3. What “quantum BPS shrinks classical BPS” can mean

In a complete finite-dimensional conserved-charge block, the manuscript gives

\[
\dim\mathrm{BPS}_{\hbar^r}^{k}
=\dim\mathrm{BPS}_{\hbar^{r-1}}^{k}
-\operatorname{rank}d_r^{k}
-\operatorname{rank}d_r^{k-1}.
\]

Thus the dimensions of the successive survivor spaces cannot increase. These spaces are subquotients of `H(Q_0)`. A subquotient is not a canonical embedded subspace; a splitting is an additional choice. This dimension statement also does not say that the full product is a restriction of the classical multiplication table.

The manuscript explicitly records in `ch9-rescaling-cohomology`, lines 4570–4581, that transfer preserves regular cohomology before division, while division by `\hbar` removes torsion. After inverting `\hbar`, all transfer stages give the same localized cohomology. Finite bounded sectors supply the termination needed to extract its finite survivor dimension.

There is an additional filtration distinction in any use of `E_\infty`:

* With a specified convergent multiplicative filtration, the terminal page is the **associated graded** of cohomology. The associated graded records successive filtration quotients; it does not solve multiplicative extension problems. See [Stacks Project, Definition 12.24.9](https://stacks.math.columbia.edu/tag/012U) and [Lemma 12.24.11](https://stacks.math.columbia.edu/tag/012W) for the convergence qualification.
* In this manuscript's complete fixed-charge sectors, the existing Taylor count `n_+` or `n_-` gives a bounded filtration: `Q_0` preserves it, `Q_r` raises it by `r`, and the order-`r` marked product correction raises it by `r`. Over `\mathbb C((\hbar))`, that bounded filtration can be used for the associated-graded statement. The obstruction maps differ from the filtered-complex maps by the corresponding invertible powers of `\hbar`.
* The `\hbar`-adic filtration of the **already localized** cohomology cannot be used for that claim: multiplication by `\hbar` is surjective there, so all its `\hbar`-power submodules are the entire module. It has zero successive quotients. Nor should one identify the one-copy survivor pages with all torsion strips of the ordinary `\hbar`-adic spectral sequence over power series.

Accordingly, a product whose leading filtration class vanishes can have its first nonzero term in a later filtration quotient. This does not add a new independent state beyond the survivor census. It changes the expression of an already available class as a product.

## 4. The first product correction inferred from formal traces

The `bmn_633` archived implementation obtains a solution of `Q_0P_1=-Q_1P_0` from formal traces. It does not directly evaluate all marked product graphs. That method can nevertheless determine the required **cohomology class**, provided its precise bridge to the marked product is established.

For derivative-free inputs, the current manuscript's `eq-2-34`, lines 3186–3210, is

\[
[\hbar](A\star B)
=\frac{i}{64\pi^2}\int d^3\theta\,C_X{}^{YZ}
(\partial_{+\dot a}C^X)\,
\partial_+{}^{\dot a}\!\left(\frac{\delta A}{\delta C^Y(\theta)}\right)
\frac{\delta B}{\delta C^Z(\theta)}.
\]

The factor `1/2` here is the exact simplex integral. The derivative differentiates the uncontracted fields of `A` before insertion points coincide. The functional derivatives use the component signs and factors in `eq-A-16`, lines 4938–4950, and the contraction uses `eq-A-20` / `eq-A-17`, lines 1679–1688 / 4952–4954. In particular, tree topology alone does not fix the coefficient, the Koszul signs, or the cyclic trace derivative.

The formal-trace argument is sufficient if all of the following are true:

1. The formal algebra retains every graded cyclicity and symplectic reversal relation used by the native matrix evaluation and includes the full relevant charge sector.
2. The native `Q_1` is the same operator as the marked-product Ward identity, in the repository's existing normalization. A normalization of `Q_1` cannot be changed independently of the product coefficient.
3. Finite-colour evaluation intertwines `Q_0`; formal `Q_1` and the marked product are obtained with the same invariant metric and symplectic completeness relation.
4. Their coefficients are polynomial in the defining dimension, with the closed colour loops evaluated in that dimension. At sufficiently large ranks, evaluation of the bounded-degree formal trace space is injective. The finite-rank Ward identity at all those ranks therefore implies the formal Ward identity coefficient by coefficient as a polynomial identity, which can then be evaluated at defining dimension six.
5. The asserted zero formal cohomology is used in precisely the space for which its complete ranks were calculated. Here the archived calculation is in the highest-weight subspace. The actual marked coefficient must first be projected into that same subspace; a zero highest-weight cohomology does not imply zero cohomology of the entire weight space.

Under those conditions the highest-weight projection of the actual marked `P_1` and the solved formal highest-weight `P_1` have the same `Q_0`-variation. Their difference is a formal highest-weight cocycle. The archived equality `7760-4492-3268=0`, if its complete block ranks are independently certified, makes **this projected difference** a formal boundary. Its specialization at six colours remains a boundary. Application of that highest-weight acyclicity to the unprojected coefficient would be a gap.

The paper proves the Ward identity and provides the contractions. It does not itself prove that the specific archived `trace_descent.action` implementation obeys the convention bridge above. That computational dependency must be checked or expressly retained. A formal closure residual of zero alone does not prove that an arbitrary finite-rank completion is the marked product, because finite-rank `H(Q_0)` can be nonzero even when its stable formal counterpart vanishes.

Likewise, the archived native value `-112` is a numerical assertion in the existing native conventions. It must not be silently relabelled as the coefficient in the manuscript's displayed `i/(64\pi^2)` normalization without the existing conversion factors. No new normalization is proposed here.

**Follow-up checks in this audit:** `marked_product_audit.py` subsequently evaluated the one-loop marked contraction directly on all 1101 graviton recipes. Its 15122-term result satisfies the formal Ward identity against the unchanged native `Q_1`, with 6056 terms on each side and zero residual; the independent quadratic control has exact ratio one without fitted rescaling. However its two flavour raising images have 4960 and 7309 terms: the raw first coefficient is not a strict highest-weight cochain. This exposed the highest-weight comparison gap rather than a failure of the Ward identity.

The existing exact extremal projector gives a 17471-term highest-weight first coefficient. A saved 9638-term primitive, with denominator 408240, has classical image equal to its 17342-term difference from the archived first coefficient. Both construction and a separate verify-only replay compare the entire formal trace dictionary and give zero residual. The certificate is `direct_boundary/direct_boundary.json.gz`, SHA-256 `7c03569c2c5bdb78650db9aa9c3096fa45b8b5ea55dcdd194c963dc764c43b11`. Thus the projected comparison now has an explicit boundary, rather than only a dimension argument.

The whole 1101-term recipe is also exactly highest weight in the **free graded-commutative polynomial algebra on the protected generators**, before trace evaluation; `direct_boundary/covariance_receipt.json` records zero images for both flavour roots and dotted spin. The generator-to-trace map is checked to intertwine those actions by `check_factor` inside the reconstructed recipe. The all-order quantum ring theorem therefore maps this free generator polynomial to a highest-weight class in full `H(\mathbf Q)`. Ordered marked products need not be highest weight on cochains, but exact highest-weight projection acts as the identity on this full quantum class. This proves that the raw and projected completed products are full-`\mathbf Q` cohomologous. After inverting `\hbar`, their divided residuals have the same class as well. Before inversion those divided residuals can differ by `\hbar` torsion; cancellation in regular cohomology is not justified merely by this argument.

[DIRECT_PRODUCT_REVIEW.md](DIRECT_PRODUCT_REVIEW.md) records the contraction and projection review. The repaired bridge distinguishes an explicit **projected first-order boundary** from the **all-order cohomological equivalence** of raw and projected products. It does not assert that a primitive for the unprojected first-order difference was calculated. The finite-colour coefficient and incoming-source decisions require their separate certificates.

## 5. Correction and exact role of the earlier toy example

The already-used example has even `x,y`, odd `K`, ordinary multiplication, and

\[
\mathbf Qx=\mathbf Qy=0,\qquad \mathbf QK=x^2-\hbar y.
\]

If the previous explanation assigned weights `1,2,2` to `x,y,K`, those numbers must be called an auxiliary conserved weight. They are **not** consistent cohomological degrees for an operator of degree `+1`. A consistent cohomological grading is `0,0,-1`, respectively; equivalently the example can be read only with its stated parity. This is a correction to the explanation of the example, not to the manuscript.

Take polynomials in `x,y` with coefficients in `\mathbb Q[[\hbar]]` and one exterior generator `K`. On an even polynomial times `K`, the differential is multiplication by `x^2-\hbar y`. This polynomial is a non-zero-divisor, so odd cohomology vanishes. Thus

\[
H(Q_0)=\frac{\mathbb Q[x,y]}{(x^2)},\qquad
H(\mathbf Q)=\frac{\mathbb Q[[\hbar]][x,y]}{(x^2-\hbar y)}.
\]

Division by the monic polynomial in `x` gives a unique expression as a linear combination of `y^m,xy^m`, `m\ge0`. Therefore regular quantum cohomology is free over `\mathbb Q[[\hbar]]` with that basis and has no `\hbar` torsion. Every classical normal form has a closed lift, so all obstruction differentials vanish. Nevertheless,

\[
[x]^2=0\quad\text{classically},\qquad
[x]^2=\hbar[y]\ne0\quad\text{quantum mechanically}.
\]

After localization the quantum ring is `\mathbb Q((\hbar))[x]`, with `[y]=[x]^2/\hbar`. The classical ring after scalar extension still has the nonzero nilpotent `[x]`. Consequently these rings cannot be isomorphic: a ring isomorphism preserves nilpotence. The dimension in each auxiliary conserved-weight sector is unchanged. This is an exact algebraic counterexample to “survivor dimensions and all page products determine the full ring”; it is not a calculation in four-dimensional Yang–Mills theory.

## 6. Consequences for the algorithms

**No change is forced in the differential/rank algorithm merely by a deformed relation.** A correct implementation of `Q_n`, complete finite-colour identities, all homogeneous corrections, lower-image quotients and exact obstruction certificates still computes the same survivor spaces. Classical cohomology and classical fortuitous counts retain their original meaning.

A computation of the **full quantum multiplication table** needs more information. For each chosen pair of full representatives it must retain the marked product coefficients and reduce the full product modulo the full differential. If a classical relation vanishes, it must compute the divided residual and all admissible incoming boundaries rather than discard that product immediately. A “quantum monotone/fortuitous” classification based on the generated full product algebra likewise cannot be read off from the classical monotone subspace alone.

The present workflow already leaves the complete product-table gate `L-F05` open, and the operator-level duality gate `L-F06` open. Theorems, a single relation, or matching survivor dimensions do not by themselves satisfy those gates.

## 7. Minimal targeted manuscript clarification

No retraction of the audited theorem statements is warranted on this issue. Immediately after `the-graviton-part-of-the-cohomology`, the following sentence would remove the plausible overreading:

> The construction uses a chosen polynomial presentation in single-graviton representatives. Independence of bracketing and graded permutations does not assert independence under arbitrary classical polynomial relations: distinct presentations of one classical class may differ after completion by a positive-order quantum cocycle, as in equation `eq-product-classical-relation`.

For any explanation of the terminal page, specify the bounded filtration and coefficient field, and say “associated graded” rather than “the full quantum ring.” The existing manuscript already distinguishes the regular and localized cohomologies in `ch9-rescaling-cohomology`; that distinction should be preserved in supplementary discussions.

**Claims to withdraw if made in earlier chat or ancillary notes:** that `Q_0`-exact products must be full `\mathbf Q` boundaries; that surviving classical classes have a canonical completion independent of all polynomial presentations; that complete survivor dimensions alone determine full quantum fortuitous counts under a new product-based definition; or that the `j=24` relation has been independently verified solely because its archived summary contains a nonzero coefficient. None of these withdrawals alters the ring theorem itself.
