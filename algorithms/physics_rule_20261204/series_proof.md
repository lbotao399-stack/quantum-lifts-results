# Exact rank-dependent scalar singlet multiplicities

The physical variables and normalization are unchanged. Fix
`theta=(m,m,m)`, `n_plus=n_minus=0`, `Y=3m`, `j=6m`, with integer `m>=1`.
The sector is the **complete flavour SU(3) singlet**, with all gauge invariants
and all native classical predecessors retained. The vacuum coefficient at
`m=0` is used only to write generating series. The formal variable `t` below
counts `m`; it is not a coupling or a rescaling of an operator.

The domain, exact rule and twelve prospective tests were published in commit
`8a0b10a6f4e47aba3a861109c16fd41e6d887bf3` before the independent target
calculation. The registration file and `rule.py` remain byte-identical.

## Native input and the representation whose multiplicity is counted

The complete native quotient proof is in `native_proof.md`. It identifies
the scalar quotient with polynomial functions on three copies of the
traceless diagonal Cartan, invariant under the full permutation group.
This is a scheme-level identity; replacing a commuting ideal by its radical
would not supply the needed statement. Classical boundaries are the entire
invariant commutator ideal, not a selected list of trace identities.

This scalar reduction and the general protection of the surviving scalar
quotient are **inherited inputs**, already recorded in the frozen public
[N=4 chapter, "Exact vacuum detector"](../../nonperturbative-lift/research/22-n4-sym.md)
and the earlier
[N=4 nonperturbative constraints, section 1](../../nonperturbative-lift/sources/notes/duality_nonpert/n4_nonpert_constraints.md).
They are not new claims of this release. The new consequence is the explicit
complete equal-charge singlet multiplicity at every level, including the
rank-dependent odd thresholds and exact recurrences proved below.

Let the standard representation of the permutation group on `N` letters
be the hyperplane whose coordinates sum to zero, of dimension `N-1`.
This is the three-copy Cartan colour representation. The Cauchy decomposition
of homogeneous polynomials separates colour from flavour. A flavour SU(3)
singlet at total scalar degree `3m` is precisely the rectangular Schur
representation with row lengths `(m,m,m)`. Thus the required multiplicity is
the multiplicity of the trivial permutation representation in this Schur
representation of the standard colour representation. This counts actual
cohomology classes after the complete native quotient.

For a permutation with cycle lengths `mu`, its characteristic determinant
on the standard colour representation is

\[
\det(1-t\,\sigma|_{\sum x_i=0})
=\frac{\prod_{\ell\in\mu}(1-t^\ell)}{1-t}.
\]

Consequently the trace on its degree-`r` symmetric power is the coefficient
of `t^r` in `(1-t)/product(1-t^ell)`. The rectangular Schur character is the
three-by-three Jacobi--Trudi determinant with entry at row `i`, column `j`
equal to that symmetric-power trace at degree `m-i+j`. Negative degrees
are zero, and degree zero is one. Averaging this character over all
permutations gives exactly the registered `SU(6)` rule. A cycle partition
with `a_ell` cycles of length `ell` has centralizer order
`product ell^a_ell * a_ell!`, which is why the rule divides each term by that
number. There is no fitted parameter or per-sector output table.

## SU(4): the determinant character

The standard colour representation has dimension three. Its Schur
representation of shape `(m,m,m)` is its determinant to the power `m`.
The determinant of a permutation on the standard representation is its
permutation sign. The invariant multiplicity is therefore one at every
even `m` and zero at every odd `m`. Including the vacuum, the exact series is

\[
\sum_{m\ge0}\dim H(Q_0)_{(m,m,m;0,0),\,Y=3m}^{SU(3)\text{ singlet}}t^m
=\frac{1}{1-t^2}.
\]

The series applies here to gauge group `SU(4)` only; the same notation in
the next two displays refers to the gauge group specified by its heading.

## SU(5): a sign character forces the first odd singlet to level 78

The standard colour representation has dimension four. The exact
representation identity is

\[
\mathbb S_{(m,m,m)}(\mathbb C^4)
=(\det)^m\otimes\operatorname{Sym}^m((\mathbb C^4)^*).
\]

The permutation representation is self-dual. For even `m`, its invariant
multiplicity is the degree-`m` symmetric polynomial count on five variables
with their sum set to zero. The elementary symmetric polynomials of degrees
`2,3,4,5` freely generate this invariant algebra.

For odd `m`, the required degree-`m` polynomial must transform by the sign
character. Such a polynomial vanishes whenever two variables coincide:
the corresponding transposition fixes the point and changes its sign.
Each of the ten distinct linear factors `x_i-x_j` divides it. Their product
is the Vandermonde polynomial of degree ten; dividing by that product
leaves a symmetric polynomial. Conversely, that product times any symmetric
polynomial transforms by the sign. Therefore the odd multiplicity is
exactly the degree-`m-10` coefficient of the invariant series.

Separating the even and odd terms gives the exact identity

\[
\sum_{m\ge0}\dim H(Q_0)_{(m,m,m;0,0),\,Y=3m}^{SU(3)\text{ singlet}}t^m
=\frac{1+t^8+t^{13}+t^{15}}
{(1-t^2)(1-t^4)(1-t^6)(1-t^{10})}.
\]

The numerator terms of odd degree begin with `t^13`. All denominator
degrees are even. Hence every odd `m<13` gives zero, `m=13` gives exactly
one, and every odd `m>=13` gives a nonzero multiplicity. The first odd
singlet has `theta=(13,13,13)`, `Y=39`, `j=78`. This is a full multiplicity
statement, not merely the construction of one nonzero polynomial.

## SU(6): an exact new sequence and its unbounded recurrence

For the five-dimensional standard colour representation, the registered
cycle-index determinant gives the following exact series:

\[
\sum_{m\ge0}\dim H(Q_0)_{(m,m,m;0,0),\,Y=3m}^{SU(3)\text{ singlet}}t^m
=\frac{P(t)}{(1-t^2)(1-t^4)^2(1-t^6)^3(1-t^{10})},
\]

where `P(t)` is the following explicitly specified polynomial:

\[
\begin{aligned}
P(t)={}&1+t^4+4t^6+3t^7+10t^8+10t^9+16t^{10}+20t^{11}\\
&+25t^{12}+35t^{13}+30t^{14}+45t^{15}+38t^{16}+42t^{17}\\
&+39t^{18}+35t^{19}+33t^{20}+27t^{21}+22t^{22}+15t^{23}\\
&+15t^{24}+5t^{25}+5t^{26}+2t^{27}+t^{28}+t^{29}.
\end{aligned}
\]

In particular the complete multiplicities from `m=1` through `m=8` are

\[
0,\ 1,\ 0,\ 4,\ 0,\ 11,\ 3,\ 26.
\]

The first odd coefficient is **three** at `m=7`, so the first odd singlet
sector is `theta=(7,7,7)`, `Y=21`, `j=42`. All odd `m<7` vanish, and every
odd `m>=7` has nonzero multiplicity. This is different from the `SU(5)`
threshold and is not a Gram-determinant power count.

### Why the rational identity is proved, rather than fitted

For any cycle partition of six, the symmetric-power character generating
function has only roots of unity of order dividing `60` as poles. Its
coefficients are quasipolynomials of period dividing `60`, of degree at
most four. The three-by-three determinant is therefore a quasipolynomial
of period dividing `60` on every `m>=2`. A priori its degree is at most
twelve.

The determinant is the trace of a finite-order linear operator on an actual
Schur representation. Such an operator is unitary for an invariant positive
form, so the absolute value of its trace is bounded by the dimension. The
Weyl dimension formula here is exactly

\[
\dim\mathbb S_{(m,m,m)}(\mathbb C^5)
=\frac{(m+1)(m+2)^2(m+3)^2(m+4)}{144}.
\]

On each residue class modulo `60`, a polynomial of degree greater than six
cannot obey this degree-six bound for every positive `m`. Thus every
character determinant, and its finite permutation average, has degree at
most six on every residue class. The seventh forward difference with step
`60` vanishes for every `m>=2`.

It follows that multiplying the true generating series by `(1-t^60)^7`
leaves a polynomial of degree at most `421`: for a coefficient at degree
at least `422`, the least index used in the backward difference is at least
two. The candidate denominator displayed above divides `(1-t^60)^7`, since
each of its seven factors has degree dividing `60`. Its numerator has
degree 29, below the denominator degree 38, so its numerator after the
same multiplication has degree at most 411.

`prove_series.py` computes the first **422** exact character-average
coefficients and verifies equality with this candidate rational series.
Two polynomials of degree at most 421 agreeing at all their coefficients
are equal. This proves the displayed identity for every `m>=0`. No large
`m` extrapolation or numerical fit is used. The same finite identity checks
the independently derived `SU(4)` and `SU(5)` expressions.

The denominators also give short exact recurrences. For `SU(6)`, multiply
the sequence generating function by
`(1-t^2)(1-t^4)^2(1-t^6)^3(1-t^10)`; all coefficients above degree 29 vanish.
For `SU(5)`, the corresponding product with
`(1-t^2)(1-t^4)(1-t^6)(1-t^10)` has zero coefficients above degree 15.
These recurrences determine every higher-level multiplicity from finitely
many initial values.

## Formal survival and physical consequence

The complete native argument in `native_proof.md` proves that all higher
bare kernels vanish on these scalar representatives, while any proposed
positive-order incoming source would require a negative dotted degree.
Consequently these complete classical multiplicities are also the complete
formal all-order survivor multiplicities. All allowed classical boundaries
were included before the count; no homogeneous correction freedom is fixed
to obtain survival.

The generic protection statement was already part of the cited frozen
scalar input. Its use here identifies exactly how many protected classes
occur in the newly resolved flavour-singlet components; it earns no separate
claim of a new scalar nonrenormalization theorem.

Under the repository's separately stated comparison of this relative
holomorphic complex with physical local BPS operators, the rank-dependent
first odd singlets above give protected scalar sectors and exclude a
perturbative recombination of those classes in the matched channel. This
does not decide an instanton matrix, construct a new fortuitous generator,
or complete any full-level frontier census. The level sequence is
unbounded, but its full native sector remains the one fixed in the public
registration.

## Reproduction and independent scope

Run `python3 algorithms/physics_rule_20261204/prove_series.py` from the
repository root. `series_certificate.json` stores the exact coefficients,
the finite denominator bound, the positive numerators, recurrence controls,
and code hashes. This calculation uses the prediction-side character
method. The separate literal monomial-orbit computation in
`orbit_verifier.cpp` and `verify_predictions.py` supplies the independent
native counts; it does not import this character formula.
