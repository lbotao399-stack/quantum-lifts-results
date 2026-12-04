# Quantum completion: exact classification and the limits of fixing

Date: 2026-12-04. This is a mathematical research note, not a new finite-colour calculation or a claim of new physical states.

## Scope and notation

The quantum theory is fixed: the QME solution, local-operator space, full differential `Q`, marked product, physical charges, locality conditions, and coefficient conventions are held fixed. We use the manuscript's symbols

\[
\mathbf Q=Q_0+\hbar Q_1+\hbar^2Q_2+\cdots,
\qquad
\mathcal O=\mathcal O_0+\hbar\mathcal O_1+\hbar^2\mathcal O_2+\cdots.
\]

The operator complex is the formal power-series complex over the original characteristic-zero coefficient field. Multiplication by `hbar` is injective on **cochains**. It need not be injective on cohomology. All formulas involving `hbar H(Q)` are to be read in the allowed total charge sector, including the charge/filtration shift carried by `hbar`. They do not authorize mixing operators with incompatible charges or allowing coefficients outside the stipulated locality and homogeneity class.

For the finite rational algorithm, use the manuscript's bounded homogeneous sectors. Without a proved finite bound, the statements are coefficientwise formal results and do not imply a finite terminating algorithm.

Source manuscript: [main.tex at dce551d92bb68944579064e256fbc07a797deca6](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex), especially `eq-lift-finite-freedom`, `eq-page-transfer`, `eq-two-loop-representative-transfer`, and `eq-product-classical-relation`. The homological perturbation reference used there is M. Crainic, [On the perturbation lemma, and deformations](https://arxiv.org/abs/math/0403266). The deductions below are proved explicitly rather than taken as additional external physical assumptions.

## 1. Existence is separate from ambiguity

The closedness equations are

\[
\begin{aligned}
Q_0\mathcal O_0&=0,\\
Q_0\mathcal O_1&=-Q_1\mathcal O_0,\\
Q_0\mathcal O_2&=-Q_2\mathcal O_0-Q_1\mathcal O_1,\\
Q_0\mathcal O_3&=-Q_3\mathcal O_0-Q_2\mathcal O_1-Q_1\mathcal O_2.
\end{aligned}
\]

At a given order, an arbitrary `Q0`-closed addition to a solution is allowed by that order's equation. It is **not automatically an all-order free parameter**: its higher-loop images can be required to cancel later obstructions. Thus one must distinguish partial-completion freedoms from differences of two completed quantum cocycles.

A classical class may admit no completion. A class admitting a completion may nevertheless be a target of an incoming differential and have only a torsion completion unless another surviving class is deliberately mixed in. Closedness and nontrivial generic quantum cohomology are different requirements.

## 2. Exact classification for one fixed classical class

Suppose a closed completion `O` exists. First fix the literal classical representative. If `O'` is another completion with the same literal `O0`, then

\[
\mathcal O'-\mathcal O=\hbar Z,
\qquad
0=\mathbf Q(\mathcal O'-\mathcal O)=\hbar\mathbf QZ,
\qquad
\mathbf QZ=0.
\]

Conversely, every allowed closed `Z` gives a completion `O+hbar Z`. Therefore

\[
\boxed{
\mathcal O'=\mathcal O+\hbar Z,\qquad\mathbf QZ=0.
}
\]

If only the classical **cohomology class** is fixed, write

\[
\mathcal O'_0-\mathcal O_0=Q_0\mathcal X_0.
\]

Then `O'−Q X0` has literal leading term `O0`, and hence

\[
\boxed{
\mathcal O'=\mathcal O+\mathbf Q\mathcal X_0+\hbar Z,
\qquad \mathbf QZ=0.
}
\]

No new class-level ambiguity is introduced by choosing a different representative of the same classical class.

Passing to quantum cohomology gives the complete nonempty fibre:

\[
\boxed{
\{[\mathcal O']_{\mathbf Q}: [\mathcal O'_0]_{Q_0}=[\mathcal O_0]_{Q_0}\}
=[\mathcal O]_{\mathbf Q}+\hbar H(\mathbf Q).
}
\]

The parameter `Z` is redundant:

\[
[\mathcal O+\hbar Z]_{\mathbf Q}=[\mathcal O]_{\mathbf Q}
\quad\Longleftrightarrow\quad
\hbar[Z]_{\mathbf Q}=0.
\]

Accordingly, the effective parameter space is the image `hbar H(Q)`, equivalently `H(Q)` divided by its subspace annihilated by `hbar`. It is not the full unconstrained vector space of classical classes. The fibre is an affine coset; its origin is the selected completion `O`.

**Uniqueness criterion.** A liftable classical class determines a unique regular quantum class precisely when `hbar H(Q)=0` in the allowed shifted sector. This can happen because the relevant sector is empty or because all its classes are annihilated by `hbar`. Merely fixing a representative modulo `Q`-exact terms does not remove a nonzero `hbar H(Q)` ambiguity.

## 3. Reduction exact sequence and the complete obstruction

The reduction map sends a quantum class to the classical class of its constant coefficient. It is well defined because a quantum boundary has a classical boundary as its constant coefficient. The short exact sequence of cochain complexes given by multiplication by `hbar` and reduction modulo `hbar` yields

\[
0\longrightarrow
H^k(\mathbf Q)/\hbar H^k(\mathbf Q)
\longrightarrow H^k(Q_0)
\longrightarrow
\{u\in H^{k+1}(\mathbf Q):\hbar u=0\}
\longrightarrow0.
\]

The last arrow is explicitly

\[
[\mathcal O_0]_{Q_0}
\longmapsto
\left[\frac{\mathbf Q\mathcal O_0}{\hbar}\right]_{\mathbf Q},
\]

where the constant cochain `O0` is used as a lift. The numerator has no constant coefficient because `Q0 O0=0`. Its quotient is closed since

\[
\mathbf Q\left(\frac{\mathbf Q\mathcal O_0}{\hbar}\right)=0,
\qquad
\hbar\left[\frac{\mathbf Q\mathcal O_0}{\hbar}\right]_{\mathbf Q}
=[\mathbf Q\mathcal O_0]_{\mathbf Q}=0.
\]

If this obstruction vanishes, `Q O0/hbar=Q X` for a regular local cochain `X`, and

\[
\mathbf Q(\mathcal O_0-\hbar\mathcal X)=0.
\]

Conversely a completion `O0+hbar O1+...` makes this class exact. This packages **all-order** existence into a single exact obstruction; it is not a shortcut for calculating the full cohomology. Its successive coefficients are resolved by the manuscript's obstruction procedure.

For any finite jet order, the same argument replaces `hbar` by `hbar^{r+1}`. Two full quantum classes with the same cohomology class modulo that power differ by `hbar^{r+1}H(Q)`. This is equality of truncated cohomology classes, not merely agreement of arbitrary basis coordinates.

## 4. Torsion and localization cannot be suppressed

After inverting `hbar`, two regular completions of the same classical class represent the same generic quantum class if and only if their difference is `hbar`-power torsion. Thus

\[
[\mathcal O+\hbar Z]=[\mathcal O]
\quad\text{in generic cohomology}
\quad\Longleftrightarrow\quad
\hbar^r[Z]=0\text{ for some finite }r.
\]

The classical reduction map is **not defined on the Laurent field**: multiplying a representative by `hbar^{-1}` can eliminate its regular classical limit. To discuss completion of a specified classical class at generic coupling, retain the regular formal complex (the integral lattice) as part of the data, and then localize its specified fibre. One must not conclude that the fibre is all generic cohomology just because `hbar` becomes invertible.

There is a useful warning concerning the word *survival*. A torsion classical direction may have a torsion completion `T`, but `T+hbar Z` is another completion of the same leading class whenever `Z` is closed. If `Z` survives generically, then `T+hbar Z` does too, with generic class `hbar[Z]`. This does not rescue the classical torsion direction as an additional BPS state: it attaches an already surviving direction at higher order. The spectral-sequence subquotient removes the incoming direction and counts independent survivors correctly. A fixed classical label alone cannot distinguish this attachment.

## 5. Why zero higher cohomology components is not a general fixing rule

The following finite complex is an exact counterexample. The symbols in this subsection are toy basis vectors only, unrelated to the gauge-theory letters. Take degree-zero vectors `a,b`, a degree-one vector `c`, and

\[
Q_0=0,\qquad
Q_1a=0,\quad Q_1b=c,\quad Q_1c=0,
\qquad
Q_2a=c,\quad Q_2b=Q_2c=0,
\]

with all higher `Qn` zero. Every composition of two displayed differentials is zero, so `Q^2=0` exactly. The classical class `a` has the completion

\[
\mathbf Q(a-\hbar b)
=\hbar^2c-\hbar(\hbar c)=0.
\]

However,

\[
\mathbf Qa=\hbar^2c\ne0.
\]

Since `Q0=0`, the correction `−b` is entirely a nonzero classical cohomology component. A rule setting all higher classical-cohomology components to zero rejects this valid lift. The first equation allows the `−b` adjustment; the second equation requires it:

\[
Q_1a=0,
\qquad Q_2a+Q_1(-b)=c-c=0.
\]

In fact

\[
H^0(\mathbf Q)=\mathbb C[[\hbar]](a-\hbar b),
\qquad
H^1(\mathbf Q)=\bigl(\mathbb C[[\hbar]]/(\hbar)\bigr)c.
\]

This can be made a unital differential graded algebra by declaring every product among `a,b,c` to vanish. Compatible formal gradings can be assigned. It is not asserted to be a gauge-theory sector.

The manuscript already accounts for precisely this issue through the `h1` term in `eq-two-loop-representative-transfer`. Thus the counterexample does not refute that construction; it excludes an oversimplified fixing prescription.

## 6. What a contraction fixes and what it leaves free

Use the manuscript's first deformed contraction. Every full cocycle obeys

\[
\mathcal O=i_0(\hbar)\pi_0(\hbar)\mathcal O
+\mathbf Q h_0(\hbar)\mathcal O.
\]

The first factor is a chosen representative modulo quantum boundaries, but its argument must satisfy the **full transferred differential**:

\[
\mathbf Q^{(1)}\pi_0(\hbar)\mathcal O=0.
\]

Conversely, if a formal series in classical cohomology has this property, applying `i0(hbar)` produces a full quantum cocycle. Regular cohomology is computed with the transferred differential `hbar Q^(1)`, including its factor of `hbar`; dropping that factor loses torsion. The contraction condition removes exact-representative freedom. It does not choose which solution of the transferred differential represents the classical input.

Fixing the transferred argument to a constant classical vector works only if that constant vector is killed by every coefficient of `Q^(1)`. A general liftable class may require a nonconstant transferred argument, as the preceding example proves. Successive page contractions or a simultaneous complete system of closure equations provide legitimate ways to determine the necessary adjustments.

## 7. No canonical completion from the classical class and Q alone

There is no universal completion assignment invariant under all admissible changes of operator coordinates. A simple obstruction already appears for zero differential. Take two compatible positive-degree generators and the unital formal algebra automorphism

\[
a\longmapsto a+\hbar b,\qquad b\longmapsto b.
\]

It preserves the differential, the product, and the classical algebra, because it is the identity modulo `hbar`. It moves every possible lift of the classical generator `a`: the change has leading term `hbar b`. Additional loop/filtration weights can be chosen so that the map preserves the total grading. Hence no rule using only the classical class and the unmarked quantum algebra can select a lift invariant under this symmetry.

This is a no-go statement for a universal **natural** choice, not a claim that every physical sector has ambiguity. An actual sector may satisfy the uniqueness criterion in Section 2, and additional physical structure can select one lift.

## 8. A complete computational fixing prescription

A reproducible convention can fix an operator completely once the following data are specified.

1. Fix the quantum theory and local product prescription, including the admissible coefficient ring and gradings.
2. Fix bases and ordering for the finite incoming, operator, and outgoing spaces, with certified completeness and trace relations.
3. Use the homogeneous termination bound to include every allowed coefficient `O_s` and every possibly nonzero coefficient of `Q O`. Do not stop the closure test at the last power present in `O`: applying `Q` can produce higher powers.
4. Solve the complete affine rational system for `O_s` with the specified `O0`. Inconsistent means no completion in this complete allowed sector. Consistent means all completion differences are the exact homogeneous nullspace with zero leading term.
5. Compute quantum boundaries preserving the specified leading term, and the quotient of this nullspace by those boundaries. This is the finite-sector realization of `hbar H(Q)`.
6. Choose an explicitly recorded complement and fix every remaining coordinate in that quotient; then choose a complement to boundaries to fix the cochain representative. Equivalently, impose independent linear conditions whose restrictions to the ambiguity quotient have zero kernel and whose values are compatible with closure.
7. Re-evaluate `Q O=0` exactly and certify that the selected conditions remove the full ambiguity space, not just its first-loop approximation.

Exact row reduction with all free variables fixed in a documented global system gives one deterministic convention. It does not provide a basis-independent physical preferred operator. Imposing zero correction coordinates **before** solving all closure equations can fail, as Section 5 shows. At unbounded order an additional convergence/completeness argument is required; a finite truncation is not an all-order uniqueness certificate.

## 9. What must be added for physical identification

The mathematical ambiguity separates three questions.

| Change | Class-level effect in the fixed theory |
|---|---|
| Add a full `Q` boundary | Same quantum class |
| Add `hbar Z` with `hbar[Z]=0` | Same regular quantum class, even if `Z` itself is nontrivial |
| Add `hbar Z` with nonzero `hbar[Z]` | A different quantum operator class with the same classical limit |
| Apply a simultaneous invertible operator-basis change and transport products and correlators | An equivalent description; no new state count or theory |
| Change the QME action by a nontrivial admissible deformation | A separate deformation-of-theory problem; outside fixed-completion freedom |

To identify one physical operator, one can specify a source coupling and renormalization conditions, a protected-multiplet dictionary with normalization and mixing data, or a complete set of physical matrix elements that is injective on the ambiguity space. Those conditions are additional input. A two-point norm alone generally does not fix a direction in a degenerate protected space; a harmonic representative alone fixes only the representative of an already chosen quantum class. A transport rule over a coupling space additionally needs its connection and a path, and may have holonomy.

For a graviton polynomial, fixing the actual protected generator classes and taking their actual quantum products fixes its completed product class. It need not define a multiplicative section from the classical graviton ring: a classical polynomial relation can acquire a nonzero quantum remainder. The audited `j=24` relation is an explicit instance under the fixed generator dictionary. Whether a remainder can be eliminated by *changing that dictionary* is a separate deformation-equivalence problem; the equation for one fixed dictionary alone does not prove invariance under every allowed generator redefinition.

## 10. Consequences for the manuscript and algorithms

The existing `eq-lift-finite-freedom` is correct with the torsion and charge restrictions stated there. It already gives the basic affine classification. The additional material above supplies the reduction exact sequence, an explicit failure mode of naive fixing, the need for a regular lattice when discussing generic classes, and a precise finite-sector uniqueness contract.

No change to the definition of quantum cohomology or the well-definedness of its ring product follows. The necessary algorithmic change is an optional **completion-identification layer**: return the ambiguity quotient and the fixing conditions together with a completed representative. A routine that returns a single arbitrary representative must not label it as a canonical physical completion merely because it solves `Q O=0`.

Novel physical content cannot be established by counting arbitrary completion parameters: they re-use existing quantum classes. The potentially physical questions are the invariant ring deformation, the physical source/operator identification, and the coupling-space transport of the protected states. These require additional observables or structural data beyond closure.

## 11. Exact finite reference implementation

[`finite_completion.py`](finite_completion.py) implements Section 8 for **already assembled complete finite matrices** using only Python's standard-library `Fraction`. It is not a native operator enumerator, production solver, loop-termination proof, or a new gauge-theory calculation.

Matrix conventions are explicit: operators are column vectors; incoming matrix columns are full quantum boundaries; outgoing rows encode every full quantum-closure equation; reduction rows give coordinates in classical **cohomology**. The input names and orders every basis. An explicit `complete_sector: true` declaration is mandatory and is reported as an externally justified assumption, never as a result of the matrix checks.

The implementation checks outgoing times incoming and reduction times incoming coefficientwise. It then solves the full affine system, returns a particular solution, a basis of zero-reduction cocycles, independent incoming boundary columns, and a complement representing the quantum-class ambiguity. The dimension is

\[
\dim\ker\begin{pmatrix}\text{outgoing}\\\text{reduction}\end{pmatrix}
-\operatorname{rank}(\text{incoming}).
\]

Every incoming column lies in the displayed kernel by the two exact checks. The solver extends independent incoming columns to a basis of that kernel, so the remaining columns are a quotient basis. This proves the class-ambiguity dimension for the supplied complete matrices. An inconsistent affine system returns a rational left-null functional whose pairing with the requested right-hand side is nonzero. `normal_form` removes boundary coordinates while retaining all class-ambiguity coordinates; declaring those remaining coordinates to be zero selects the documented conventional completion.

Run the bundled forced-correction example and validation suite:

```sh
python finite_completion.py finite_completion_example.json
python finite_completion.py --self-test --output finite_completion_validation.json
```

The example returns coefficients `(1,-1)` in the basis `(a,hbar b)`. Seven mathematical case groups pass: exact representative freedom, genuine class ambiguity, two homogeneous slices of a torsion model, the forced correction, a genuine obstruction with an exact separating functional, and rejection of six malformed/inconsistent input categories. In the torsion model `Q X=hbar^2 T` with an independent closed `Z`, the weight-one slice has two ambiguity directions `hbar T,hbar Z`; the weight-two slice has one, because `hbar^2 T` is a boundary. These are exact reference checks, not evidence that a particular physical sector is complete.
