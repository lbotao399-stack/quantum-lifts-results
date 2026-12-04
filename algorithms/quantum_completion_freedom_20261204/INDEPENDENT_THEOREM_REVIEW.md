# Independent review of the native j=24 completion theorem

Date: 2026-12-04. This note checks the implication from the recorded exact inputs to the completion theorem. It performs no additional finite-colour calculation.

## Scope of the assertion

The claimed number **129** concerns the existing homogeneous, highest-weight completion problem for `Sp(3)=USp(6)`, with the original normalization and coefficient grading:

\[
\begin{array}{c|c}
\text{coefficient}&\text{sector}\\\hline
\mathcal O_0&(5,2,2;1,1)_9\\
\mathcal O_1&(4,1,1;2,2)_8\\
\mathcal O_2&(3,0,0;3,3)_7.
\end{array}
\]

Every further coefficient would have a negative second and third flavour degree. Thus the native homogeneous completion has no `O_s` for `s>=3`. The count is a multiplicity-space count at highest weight, not the number of all components of the associated symmetry multiplets.

This homogeneity restriction must be stated. If arbitrary physical-charge-preserving formal finite renormalizations are allowed with `hbar` treated as a neutral scalar, `(1+c hbar) O` already supplies an additional completion outside this coefficient pattern. The unrestricted theorem remains the affine fibre `[O]+hbar H(Q)`; 129 does not replace that theorem.

## Exact inputs and their separate roles

1. The prior strict audit supplies one completed class `Fhat` with the prescribed leading class `omega_low`, and the selected protected product relation
   \[
   [P]_{\mathbf Q}=-112\hbar[\widehat F]_{\mathbf Q}\ne0.
   \]
2. The first correction slice has 4,678 rational cochain dimensions, with independently constructed incoming and outgoing rank lower bounds 2,591 and 1,958. Therefore
   \[
   \dim H(Q_0)\le4678-2591-1958=129.
   \]
3. There are 129 actual protected product recipes whose classical Cartan restrictions are independent. The reported nonzero minor residues are `227242 mod 1000003` and `361593 mod 1000033`; the independent Cartan replay also records an exact nonzero integer determinant. A nonzero minor gives rational independence. The classical Cartan restriction of a `Q0` boundary vanishes, so this gives 129 independent **classical cohomology** classes. Combining with item 2 proves equality and exhausts the first correction cohomology.
4. The last correction slice has
   \[
   \dim H(Q_0)\le476-267-209=0.
   \]
   Nilpotence gives the opposite nonnegative bound, hence its cohomology is zero.
5. The factor checks and the marked-product derivation theorem give actual all-order closed quantum products for the 129 recipes. This is the **closure input**. Cartan visibility alone would not supply closure.
6. The manuscript's `prop-cartan-image-vanishing` excludes a nonzero Cartan-visible class from every incoming differential. This is the **non-torsion input**, separate from product closure.

The native input code orders the weight as `(n_plus,n_minus,theta_1,theta_2,theta_3)`; the displayed sector convention orders flavour degrees first. These are the same sectors, not a regrading.

## Highest-weight qualification

The native agent reports exact highest-weight checks on all 129 recipes in the **free graded-commutative protected-generator polynomial algebra**, together with comparison of each factor's actual trace raising action. Evaluation by the quantum product is an equivariant map on quantum cohomology by the manuscript's ring and symmetry identities. Thus the product classes are highest weight.

An ordered marked-product **cochain** need not be literal highest weight. Choose a highest-weight cochain representative by the full symmetry-equivariant projector, as in the prior strict audit. The protected-product image is symmetry-stable, so this projection retains protected-product membership and the leading highest-weight classes. No assertion that the raw marked cochain lies in the classical highest-weight basis is needed. No new uncalculated raw first-order boundary is claimed here.

## Exhaustion of the completion fibre

For this proof only, denote the 129 chosen closed protected completions by `Z_i`; their leading classes form the complete basis of the first correction cohomology. All `Z_i` have the form `Z_i,0+hbar Z_i,1`, supported in the first and last correction slices.

Take any two allowed completions of the same classical class. After a full quantum boundary aligns their literal leading representatives, write

\[
\mathcal O-\widehat F=\hbar Z,\qquad
\mathbf QZ=0,\qquad Z=Z_0+\hbar Z_1.
\]

Exhaustion of the first correction cohomology gives constants `c_i` in the original coefficient field and a homogeneous highest-weight primitive `X_0` such that

\[
Z_0-\sum_{i=1}^{129}c_i Z_{i,0}=Q_0\mathcal X_0.
\]

Subtract the full quantum boundary:

\[
Z-\sum_{i=1}^{129}c_iZ_i-\mathbf Q\mathcal X_0=\hbar W,
\qquad \mathbf QW=0.
\]

Here `W` occupies only the last correction slice. Its zero classical cohomology gives `W=Q0 X_1`. The primitive `X_1` has flavour degrees `(3,0,0)`, so all its higher-loop actions vanish by the same flavour-degree rule. Consequently `W=Q X_1`, and

\[
Z=\sum_{i=1}^{129}c_iZ_i
+\mathbf Q(\mathcal X_0+\hbar\mathcal X_1).
\]

This proves the exhaustive formula

\[
\boxed{
[\mathcal O]_{\mathbf Q}
=[\widehat F]_{\mathbf Q}
+\hbar\sum_{i=1}^{129}c_i[Z_i]_{\mathbf Q}.
}
\]

The primitive sources have lengths 7 and 6 in the first and last correction gradings respectively. Their higher-loop output support is bounded by the same flavour degrees; subtracting a full quantum boundary therefore stays inside the specified finite homogeneous operator space. This is why the last-slice acyclicity removes the entire residual and not just its classical leading term.

## Independence and absence of hidden torsion

Let a nonzero constant linear combination of the `Z_i` be annihilated by a finite power of `hbar`. Then for a regular primitive `X`,

\[
\mathbf Q\mathcal X
=\hbar^r\sum_i c_iZ_i.
\]

The coefficients of orders below `r` solve the partial closure equations for `X`. At order `r`,

\[
\sum_i c_iZ_{i,0}
=Q_0\mathcal X_r+\sum_{j=1}^{r}Q_j\mathcal X_{r-j}.
\]

Thus the nonzero leading class would be an incoming image of the canonical obstruction filtration. The Cartan-residual theorem gives zero Cartan restriction for that image. This contradicts the independent Cartan restrictions of the `Z_i,0`. Therefore no nonzero linear combination is torsion, and the coefficients `c_i` in the boxed formula are unique.

In particular `hbar sum_i c_i[Z_i]` and `hbar^2 sum_i c_i[Z_i]` vanish only when every coefficient is zero. The possibility that a nontrivial `Z` is annihilated by `hbar` has been excluded by a theorem plus a checked Cartan minor, not assumed away.

## Product fixing and protected-image membership

Imposing the fixed product relation on a completion in this fibre gives

\[
-112\hbar[\mathcal O]_{\mathbf Q}=[P]_{\mathbf Q}
\quad\Longrightarrow\quad
-112\hbar^2\sum_i c_i[Z_i]_{\mathbf Q}=0
\quad\Longrightarrow\quad
c_i=0\quad\text{for every }i.
\]

Hence this relation selects **one regular quantum class in the specified fibre**. It does not by itself select a literal cochain representative; full quantum boundaries remain removable by a separate representative convention.

After inverting `hbar`, `Fhat` belongs to the protected-product image by the recorded `P` relation. Every `Z_i` already belongs to the regular protected-product image. Therefore **every completion in this entire 129-dimensional native fibre belongs to the generic protected-product image**. Its quantum-fortuity verdict is independent of the 129 completion choices under the adopted protected-product definition.

This does not prove that `Fhat` belongs to the regular protected-product image; the relation for `Fhat` still uses division by `hbar`. It also does not prove an unrestricted statement about arbitrary changes of protected-generator dictionary or arbitrary additional physical finite renormalizations.

## Independence from the classical primitive K

For two admissible highest-weight classical primitives `K,K'` of the fixed `P0`,

\[
Q_0(K'-K)=0.
\]

The prior source certificate in the **same highest-weight sector** gives

\[
1861-712-1149=0.
\]

Thus `K'−K=Q0 X` for a regular local primitive. The corresponding divided remainders differ by

\[
\begin{aligned}
\widehat F_{K'}-\widehat F_K
&=\frac{\mathbf Q(K'-K)}{112\hbar}\\
&=\frac{\mathbf QQ_0\mathcal X}{112\hbar}\\
&=-\frac{\mathbf Q(\mathbf Q-Q_0)\mathcal X}{112\hbar}\\
&=-\mathbf Q\left(\frac{(\mathbf Q-Q_0)\mathcal X}{112\hbar}\right).
\end{aligned}
\]

The primitive on the last line is regular because `Q−Q0` starts at order `hbar`. It has exactly the allowed source slices, terminating by the original grading. Thus the two remainders define the **same regular quantum class**, not merely the same localized class. Additional positive-order terms in a primitive change likewise contribute an ordinary regular quantum boundary after division by `hbar`.

This proof does not extend the zero-cohomology certificate from its highest-weight sector to arbitrary non-highest-weight source sectors. In particular it should not be used to assert an uncomputed raw/projected cochain comparison outside the stated sector.

## Verdict

With the displayed complete homogeneous highest-weight spaces, the fresh rank certificates, the 129 product closure and Cartan certificates, and the manuscript's full ring/symmetry and Cartan-residual theorems, the native completion fibre is exactly affine 129 over the original coefficient field. It has no torsion ambiguity, all its elements are generically protected-product classes, and the fixed protected-product relation selects a unique regular class. The proof needs no new incoming matrix computation: the general Cartan-residual theorem excludes those incoming maps. The scope restrictions above are necessary parts of this result.
