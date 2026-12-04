# An explicit mixing direction in the physical product comparison

## Scope and conventions

Use the existing defining trace, `S=Tr_N(lambda_+ lambda_-)`, the scalar
letters `gamma^I`, the native differential `Q`, and the manuscript's formal
parameter `hbar`. No field, source, trace or supercharge is rescaled.
The targets are precisely the four already reconstructed pure-gaugino
relations: SO7 at power4, SO8 at power5, and SO9 at powers5 and6.

The new calculation below establishes a concrete nonzero native mixing
direction and its exact **free** radial norm. It does not determine an
interacting physical product coefficient. Its purpose is to identify an
actual coefficient that is not fixed by the existing leading physical
comparison, rather than assuming that every allowed counterterm vanishes.

The input physical dictionary and free norm convention are those of
[the accepted physical-form packet](../physical_block_20261124/README.md).
The all-order native graph and operator-redefinition statements are those
of [the pinned manuscript](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex),
labels `local-ch8-finite-product-bound`, `eq-sum-N4`,
`product-uniqueness-ch9-p01`, and `eq-product-finite-redefinition`.

## 1. The actual polynomial and all of its charges

For each of the four targets, consider the literal gauge-invariant operator

\[
S^{p-2}\det\bigl(\operatorname{Tr}_N(\gamma^I\gamma^J)\bigr)_{I,J=1}^3.
\]

The scalar determinant is the following complete polynomial:

\[
\begin{aligned}
&\operatorname{Tr}(\gamma^1\gamma^1)
 \operatorname{Tr}(\gamma^2\gamma^2)
 \operatorname{Tr}(\gamma^3\gamma^3)
+2\operatorname{Tr}(\gamma^1\gamma^2)
   \operatorname{Tr}(\gamma^2\gamma^3)
   \operatorname{Tr}(\gamma^1\gamma^3)\\
&\quad-\operatorname{Tr}(\gamma^1\gamma^1)
        \operatorname{Tr}(\gamma^2\gamma^3)^2
      -\operatorname{Tr}(\gamma^2\gamma^2)
        \operatorname{Tr}(\gamma^1\gamma^3)^2
      -\operatorname{Tr}(\gamma^3\gamma^3)
        \operatorname{Tr}(\gamma^1\gamma^2)^2.
\end{aligned}
\]

Its native dotted-first weight and length are

\[
(p-2,p-2;2,2,2),\qquad Y=2p+2.
\]

The unchanged charge formulas give

\[
\begin{aligned}
E&=\frac{6+(2p+2)}2+(p-2)+(p-2)=3p,\\
R_I&=2-\frac{6-(2p+2)}2=p,\qquad I=1,2,3,\\
J_L&=\frac{6-(2p+2)+(p-2)+(p-2)}2=0,\\
J_R&=\frac{(p-2)-(p-2)}2=0,\\
j&=2\cdot6+3\bigl((p-2)+(p-2)\bigr)=6p.
\end{aligned}
\]

These are exactly the physical charges of `S^p`. The new operator lies in
the `t=2` slot of the full inventory already identified in
[PHYSICAL_BRIDGE_AUDIT.md](../glueball_independent_completion_20261204/PHYSICAL_BRIDGE_AUDIT.md).
It does not belong to the same native Taylor/letter slice as `S^p`.

Under the flavour transformation of the three scalars, the symmetric trace
matrix transforms by left multiplication and its transpose on the right;
its determinant therefore transforms by the square of the flavour
determinant. It is a singlet of the existing flavour SL3. In particular,
both simple raising operators and both simple lowering operators kill the
literal polynomial. The gaugino factor is a dotted-spin singlet:
raising one minus gaugino in `Tr(lambda_+ lambda_-)` gives
`Tr(lambda_+ lambda_+)=0`, because the trace metric is symmetric and the
gaugino coefficients anticommute. Lowering gives the corresponding zero.
Thus the displayed operator has the same highest flavour weight and
Lorentz labels as the target. All four flavour actions and both dotted
actions are checked on the complete exported Cartan polynomials.

The full SO6 R-symmetry highest weight also agrees. In the existing
three-component R-charge basis the remaining positive roots have the
form `e_I+e_J`. They annihilate every positive-weight scalar: their vector
representation action would require a negative-weight input. They also
annihilate a gaugino of weight `(1/2,1/2,1/2)`, since adding such a root is
not a spinor weight. The roots `e_I-e_J` are the flavour raising operators
already treated. Hence both displayed operators have highest SO6 weight
`(p,p,p)`. This does not assert that the raw normal products are already
superconformal harmonic representatives; that projection remains part of
the physical mixing problem.

## 2. Literal native closure and nonzero Cartan image

The scalar and first-gaugino jets have only the gauge-commutator tree
variation, which vanishes on these invariant traces. No higher Taylor
letter or undifferentiated relative ghost has been inserted.

For the native order-n fan action, `n+1` letters are contracted and the
component degree drops by `3n`. Every contracted letter in the displayed
operator has component degree0 or1. The component degree of the replaced
outputs would therefore obey

\[
\deg_\theta(\text{replaced outputs})
\le (n+1)-3n=1-2n<0\qquad(n\ge1).
\]

Every positive-order action on this operator consequently vanishes
termwise. The native operator is literally `Q`-closed.

There are also no `b` or `beta` letters in its factors. The marked-product
bound in the pinned manuscript is

\[
n\le\#(b,\beta\text{ in the two inputs}).
\]

The right side is zero here. Thus every product of the displayed scalar
quadratic traces and `S` is its ordinary product in the *fixed native
marked prescription*, with no positive-order marked graphs. This is a
degree calculation for the actual product, not an assumed tree-product
rule. It does not identify this prescription with an uncomputed physical
coincident product.

For a concrete valid SO Cartan evaluation, take the block matrices with
entries `J_a[2a,2a+1]=1`, `J_a[2a+1,2a]=-1`. These are evaluation inputs,
not a redefinition of the trace or of the physical unit-normalized colour
generators. They satisfy

\[
\operatorname{Tr}_N(J_aJ_b)=-2\delta_{ab}.
\]

Write the three scalar evaluations as `x_{I,a}` and the two odd gaugino
evaluations as `eta_{+,a},eta_{-,a}`, ordered by Cartan axis and then plus,
minus. The evaluated polynomial is

\[
(-2)^{p+1}
\left(\sum_a\eta_{+,a}\eta_{-,a}\right)^{p-2}
\sum_{a<b<c}
\det\begin{pmatrix}
x_{1,a}&x_{1,b}&x_{1,c}\\
x_{2,a}&x_{2,b}&x_{2,c}\\
x_{3,a}&x_{3,b}&x_{3,c}
\end{pmatrix}^{\!2}.
\]

All groups here have at least three Cartan axes, and `p-2` does not exceed
their rank. The coefficient of

\[
x_{1,1}^{2}x_{2,2}^{2}x_{3,3}^{2}
\prod_{a=1}^{p-2}\eta_{+,a}\eta_{-,a}
\]

is exactly

\[
\begin{array}{c|c|c}
\text{group}&p&(-2)^{p+1}(p-2)!\\\hline
SO(7)&4&(-2)^5\,2!=-64\\
SO(8)&5&(-2)^6\,3!=384\\
SO(9)&5&(-2)^6\,3!=384\\
SO(9)&6&(-2)^7\,4!=-3072.
\end{array}
\]

Classical Cartan restriction annihilates every tree boundary, so these
nonzero coefficients prove non-exactness over the rationals. The complete
Cartan polynomials have respectively63,336,336,84 terms, all exported in
`RESULT.json`. The original target `S^p` has zero Cartan evaluation in all
four cases. These are therefore distinct classical directions.

Under the same full pagewise Cartan-image theorem already adopted for the
pure-gaugino table, this nonzero Cartan direction cannot be an incoming
quantum boundary or hbar-torsion. Outgoing closure was proved separately
above. This last statement is a **formal native** conclusion under the
existing manuscript hypotheses; it is not an additional untwisted
all-order comparison theorem.

## 3. Exact free physical Wick form

Use the already adopted compact colour basis
`Tr(T_A T_B)=delta_AB` and canonical native radial letters. The scalar and
first-gaugino norms are each1 from the existing formula
`(a+b+s-1)!/(a! b!)`. There is no new normalization here.

The scalar determinant has six determinant-permutation terms. In its norm
there are six choices on each side and two Wick assignments for each of
the three scalar species. All

\[
6\cdot6\cdot2^3=288
\]

Wick graphs are evaluated. Counting their closed adjoint-index loops gives

\[
\begin{aligned}
\left\|\det\bigl(\operatorname{Tr}(\gamma^I\gamma^J)\bigr)\right\|_0^2
={}&24\left(\frac{N(N-1)}2\right)^3
-72\left(\frac{N(N-1)}2\right)^2
+48\left(\frac{N(N-1)}2\right)\\
={}&144\binom{N(N-1)/2}{3}.
\end{aligned}
\]

An independent calculation expands the square of an ordinary three by
three determinant in nine independent scalar variables. It has21 distinct
monomials: six squared permutation terms contribute `6*8=48`, nine pairs
whose relative permutation is a transposition contribute `9*8=72`, and
six pairs with a three-cycle contribute `6*4=24`. The exact squared norm is

\[
48+72+24=144.
\]

Cauchy--Binet expresses the scalar Gram determinant as the sum of these
squares over all three-element adjoint-index sets. Different index sets
are orthogonal because their occupations differ. There are exactly
`binomial(N(N-1)/2,3)` such sets, reproducing the complete Wick-graph sum.

For the gaugino factor, every distinct set of `p-2` adjoint indices occurs
with coefficient `(p-2)!`, up to its canonical Grassmann sign. Its norm is

\[
\|S^{p-2}\|_0^2
=((p-2)!)^2\binom{N(N-1)/2}{p-2}.
\]

A separate signed-permutation loop calculation includes all4,36,576
pairs of Wick permutations at powers2,3,4 and obtains the same polynomial.
The scalar and gaugino species do not cross-contract, so the product norm
is their product. The exact values are:

| Group | p | Scalar determinant norm | Gaugino-factor norm | Full free norm |
|---|---:|---:|---:|---:|
| SO7 |4|191520|840|160876800|
| SO8 |5|471744|117936|55635600384|
| SO9 |5|1028160|257040|264278246400|
| SO9 |6|1028160|33929280|34884728524800|

Its free cross-pairing with `S^p` is exactly zero: one operator has six
scalars and `2p-4` gauginos, while the other has no scalars and `2p`
gauginos. This occupation argument establishes a free-form zero only.
It is not a proof that the renormalized mixing coefficient vanishes. The
raw operator's norm is not asserted to be the norm of its fully projected
physical harmonic representative.

## 4. Why the adopted Ward information does not fix the physical dictionary

The manuscript's finite-redefinition theorem expressly allows an even,
local, invertible operator-coordinate change that is the identity at
order zero and preserves physical gradings. It transports both the
differential and the product. In the SO7 target consider the change

\[
(S^4)'=S^4+\hbar^2 S^2
\det\bigl(\operatorname{Tr}(\gamma^I\gamma^J)\bigr)_{I,J=1}^3,
\]

fixing the displayed added direction, the unit, and all lower-charge
operators. The two displayed directions are independent by Section2;
choose a basis containing them and extend the change by the identity on
its complement. Its inverse subtracts precisely the same hbar-squared
term. This is a local composite-coordinate change. It is **not** a new
quantization or a change of the fixed native marked prescription.

For the existing exact native source relation, the transported formulas
are

\[
\begin{aligned}
\mathbf Q'(O_0+\hbar O_1)'
&=-3\hbar(S^4)'\\
&=-3\hbar S^4
-3\hbar^3 S^2
 \det\bigl(\operatorname{Tr}(\gamma^I\gamma^J)\bigr)_{I,J=1}^3,\\
(S^2)'\star'(S^2)'
&=(S^2\star S^2)'\\
&=(S^4)'\\
&=S^4+\hbar^2S^2
 \det\bigl(\operatorname{Tr}(\gamma^I\gamma^J)\bigr)_{I,J=1}^3.
\end{aligned}
\]

Nilpotence, the product Ward identity, associativity on cohomology and
every leading comparison are preserved by transport. In particular, the
known first pairing is still `-3S^4`. The corresponding construction for
the other three targets retains their coefficients `-9,-3,-12` and adds
that same coefficient times the new direction at order three.

This does not assert a changed physical ring: the two coordinate
descriptions are isomorphic, including their torsion. It shows precisely
why nilpotence, Ward identities, the classical map and the existing first
quantum channel do not specify the all-order coefficient of a **fixed
coincident composite in a fixed normal-product dictionary**.

The change preserves physical gradings but not the native homogeneous
Taylor/letter slice. Imposing that extra homogeneity on the *physical
comparison map* would remove this example; that all-order property is not
proved by the current leading comparison. The difference between native
homogeneous completion freedom and unrestricted physical finite
renormalizations was already made explicit in
[the completion study](../quantum_completion_freedom_20261204/J24_REVIEW.md).

The adopted F-D02 packet fixes a supersymmetric minimal-subtraction
dictionary for its complete USp4 quadratic channel and checks its first
physical quantum coefficient. It does not compute this SO7 level24
product conversion. If a minimal-subtraction prescription is fixed for
all higher composites, the conversion coefficient has a definite value;
the coordinate argument is not permission to change that prescription.
It shows that its value must be calculated or proved by an additional
operator-level matching argument, rather than deduced from the Ward
identity alone.

## 5. A concrete next physical calculation

For SO7 `S^2 star S^2`, the fixed native answer has zero coefficient of
the specific protected direction

\[
S^2\det\bigl(\operatorname{Tr}(\gamma^I\gamma^J)\bigr)_{I,J=1}^3.
\]

The physical comparison must determine the coefficient of that direction
in the difference between the separated physical product and the chosen
native-to-physical image of `S^4`. At the first unresolved order, this
requires the renormalized product against a dual state in the **complete
physical mixing block**, or an operator Ward identity with every local
term accounted for. The free norm in Section3 gives a nonzero concrete
input for constructing that block; a single unprojected free bra is not
a replacement for its complete physical Gram matrix and boundary quotient.

Proving that this one coefficient is zero would remove one explicit
obstruction to the proposed matching. It would not alone close L-F05:
all remaining allowed directions, every product in the frozen table, and
the three independent native product checks remain mandatory. Conversely,
a nonzero coefficient would require the correct composite conversion; it
would not refute the intrinsic quantum-ring theorem.

**Conclusion:** the current adopted hypotheses do not supply the missing
all-order physical product dictionary. The extra obligation now includes
a named nonzero native class, its complete Cartan certificate, and an
exact positive free Wick norm, rather than an unspecified possible mixing.
The score and gate status are unchanged.
