# Direct normalized Konishi correlator

## Exact coefficient and scope

For every native scalar Taylor letter `(a,b,{i})`, the sphere-average probe
in [REGISTER.json](REGISTER.json) contributes

\[
\boxed{\frac{1}{\sqrt{30}(a+b+1)}}
\]

times that letter's ordinary radial contraction. Sum this contribution over
every scalar occurrence in each complete Wick matching. The prescription
retains all other contractions, including fermion signs and the complete
symplectic colour covariance.

The external states are precisely the 23 highest-weight states, or all 69
flavour states, in the inherited
[physical block](../physical_block_20261124/README.md). They solve both
leading interacting-supercharge equations in the positive free radial form.
This calculation gives the exact coefficient at `g_YM^0` of a direct
three-point correlator. It does not prove that all 23 states survive the
higher quantum equations.

## 1. Vacuum normalization

Use the existing compact-generator normalization
`Tr(T_A T_B)=delta_AB` and the physical scalar convention of the input
packet. The single-scalar radial norm is

\[
\langle\phi_i\mid\phi^j\rangle_0
=\frac{g_{\rm YM}^{2}}{64\pi^2}\delta_i^j.
\]

This coefficient was independently checked in
[Chang--Feng--Lin--Tao, arXiv:2306.04673v2, equation (E.13)](https://arxiv.org/html/2306.04673v2).
Their equation (3.13), with the input packet's stated Taylor rescaling,
gives the native scalar-letter norm `(a+b)!/(a! b!)`.
No field-strength normalization is needed in the new insertion.

The local Konishi scalar is the registered normal product

\[
K=:\!\operatorname{Tr}\left(\sum_{i=1}^{3}\bar\phi_i\phi^i\right)\!:
\]

with the vacuum self-contraction removed. There are three complex scalar
flavours and ten adjoint directions in `USp(4)`. Each term has one allowed
complex-scalar contraction in each direction between the two insertions.
Consequently

\[
\langle K(x)K(0)\rangle_0
=\frac{30}{|x|^4}
 \left(\frac{g_{\rm YM}^{2}}{64\pi^2}\right)^2.
\]

The positive normalization fixed by unit vacuum two-point function is
therefore exactly

\[
\frac{64\pi^2}{\sqrt{30}\,g_{\rm YM}^{2}}K.
\]

There is no additional factor of two: the definition uses a complex scalar
and its conjugate, rather than the unhalved square of a real scalar.

## 2. Unit cylinder and scalar derivatives

The sphere has radius one and volume `2*pi^2`; the insertion is its
**average**

\[
\frac{1}{2\pi^2}\int_{S^3}d\Omega\,
\frac{64\pi^2}{\sqrt{30}\,g_{\rm YM}^{2}}K(0,\Omega).
\]

Normal ordering is transported from the flat-space vacuum. This also fixes
the possible identity term on the cylinder: its vacuum expectation is zero.
Both external radial insertions are separated from this sphere, so no
coincident external insertion or integration boundary is introduced.

Let `tau` be positive cylinder time separation and `chi` the angle between
two points of the unit sphere. The conformal transformation of the free
scalar propagator gives, for one normalized colour/flavour direction,

\[
\frac{g_{\rm YM}^{2}}{64\pi^2}
\frac{1}{2(\cosh\tau-\cos\chi)}.
\]

For integer scalar harmonic degree `n`, the elementary geometric-series
identity is

\[
\frac{1}{2(\cosh\tau-\cos\chi)}
=\sum_{n=0}^{\infty}e^{-(n+1)\tau}
  \frac{\sin((n+1)\chi)}{\sin\chi}.
\]

The degree-`n` harmonics have dimension `(n+1)^2`. Their normalized addition
kernel is `(n+1)/(2*pi^2)` times the displayed angular function. Its exact
normalization follows from its diagonal value and

\[
4\pi\int_0^\pi\sin^2((n+1)\chi)\,d\chi=2\pi^2.
\]

Hence the squared field coefficient for a sphere-normalized oscillator
of energy `n+1` is

\[
\frac{2\pi^2}{n+1}\frac{g_{\rm YM}^{2}}{64\pi^2}
=\frac{g_{\rm YM}^{2}}{32(n+1)}.
\]

In the equal-energy external matrix element the two-creation and
two-annihilation terms vanish: they change the free energy by a strictly
positive or strictly negative sum of oscillator energies. The
number-preserving term, after the sphere average and the fixed vacuum
normalization, has coefficient

\[
\frac{1}{2\pi^2}
\frac{g_{\rm YM}^{2}}{32(n+1)}
\frac{64\pi^2}{\sqrt{30}\,g_{\rm YM}^{2}}
=\frac{1}{\sqrt{30}(n+1)}.
\]

A symmetric scalar derivative of degree `n=a+b` belongs to that complete
harmonic representation. Rotation covariance makes this factor independent
of the retained symmetric spinor indices. The native Taylor factorials
multiply its ordinary two-point and inserted three-point contraction in
the same way, so they cancel in their ratio. The complete native
single-letter inserted contraction is consequently

\[
\frac{(a+b)!}{\sqrt{30}\,a!\,b!\,(a+b+1)}.
\]

At the declared left spin one, scalar derivative order is at most two.
The three factors relative to the ordinary contraction are therefore

\[
\frac1{\sqrt{30}},\qquad
\frac1{2\sqrt{30}},\qquad
\frac1{3\sqrt{30}}.
\]

An independent geometric control uses a unit null polarization for the
scalar descendants. Under normalized `S^3` measure, the squared length
in either fixed real two-plane is uniformly distributed on `[0,1]`.
The three angular moments are exactly

\[
\int_0^1du=1,\qquad
\int_0^1u\,du=\frac12,\qquad
\int_0^1u^2\,du=\frac13.
\]

The common physical scalar contraction and its vacuum normalization then
give the same three factors. These controls are recorded in
[independent-y8.json](independent-y8.json).

This derivation concerns the actual local scalar and its separated
correlator, rather than an independently chosen matrix on cohomology.

## 3. All multiparticle Wick matchings

For a trace monomial, the rational weight before the common `1/sqrt(30)`
is

\[
\sum_{\text{scalar occurrences }(a,b,\{i\})}\frac1{a+b+1}.
\]

The local insertion chooses one scalar occurrence. Its two scalar legs
replace that occurrence's ordinary bra-ket contraction by the factor
derived above. Every remaining leg contracts exactly as in the ordinary
physical metric. Summing over chosen occurrences gives the displayed
weight with its correct multiplicity. No Wick pairing between different
trace factors is excluded.

Two monomials with a nonzero ordinary Wick pairing have identical multisets
of scalar oscillator degrees. They therefore have the same rational
weight. The weighted form is Hermitian. All inherited finite-colour
relations remain null because an identically zero trace polynomial has
zero separated correlator with every local insertion.

The construction checks every monomial in all 1539 universal cochain rows.
Each row has a single rational weight; every nonzero finite Gram entry
joins rows of the same weight. Multiplying that Gram column by its weight
therefore evaluates the full insertion. The complete finite embedding is
also checked to preserve these weights and to kill every null relation.

Finally, bilinearly evaluating this form on the supplied explicit harmonic
state coefficients gives the requested three-point matrix. The state
coefficients are the existing simultaneous solutions of the outgoing and
radial-adjoint equations. They are not replaced by a chosen subset of
cochain directions.

## 4. Exact nontriviality before any spectral computation

At native length six the flavour Taylor degrees sum to four. Each scalar
uses one flavour degree, so every monomial contains at most four scalars.
Every scalar weight is nonnegative and at most one. Positivity of the
complete free oscillator form consequently gives, for every nonzero
length-six state,

\[
0\ \leq\
\frac{\left\langle\text{state}\middle|
 \frac1{2\pi^2}\int_{S^3}
 \frac{64\pi^2 K}{\sqrt{30}\,g_{\rm YM}^{2}}\,d\Omega
 \middle|\text{state}\right\rangle_0}
 {\langle\text{state}\mid\text{state}\rangle_0}
\ \leq\frac4{\sqrt{30}}.
\]

At length eight the dotted Taylor degrees vanish and the flavour degrees
sum to ten. There are no gaugino letters, since the constant ghost is
absent. The difference between total flavour degree and length is two;
there must be either two matter fermions and six scalars, or one field
strength and seven scalars. All these scalars have zero derivative order.
For every nonzero length-eight state the same ratio therefore lies in

\[
\left[\frac6{\sqrt{30}},\frac7{\sqrt{30}}\right].
\]

These are operator inequalities in the positive free Fock form, so they
remain true on gauge-invariant states and after every finite-colour null
relation is imposed. They do not depend on a coordinate norm.
There are 21 nonzero harmonic states of length six and one of length
eight. The disjoint intervals prove that the complete insertion matrix
is not a scalar multiple of the physical metric.

The final exact data sharpen these bounds. In the packet's existing
spectral variable `x`, equal to `sqrt(30)` times the normalized physical
probe value, the intervals are

| Native length | Number of roots | Strict interval |
|---:|---:|---|
| 6 | 21 | `0 < x < 4` |
| 7 | 1 | `4 < x < 6` |
| 8 | 1 | `6 < x < 7` |

For length six, positivity and Hermiticity give real roots in `[0,4]`;
the two exact endpoint values of the characteristic polynomial are
nonzero. For lengths seven and eight, the recorded rational numerators
obey the indicated strict inequalities after multiplication by their
positive denominators. The receipt checks these inequalities and
independently reconstructs the full length-eight pairing from all
22,201 finite Gram entries. Its ratio before the common `1/sqrt(30)` is

\[
\frac{1858069164968708107863595310547028908233463087915404501}
{308914541424896845115716568679345938006341893920120610}.
\]

The separate degree-21 irreducibility certificate, using reduction at the
prime 163, gives distinct characteristic-zero algebraic roots once that
certificate is checked: irreducibility in characteristic zero implies
separability. This claim concerns the scaled variable `x`. The interval
review does not substitute for the separate irreducibility verification.
All three flavour weights repeat the same multiplicity data.

## 5. Basis changes and physical mixing

The direct correlator and the physical two-point form are sesquilinear
forms on the same complete 23-dimensional multiplicity space. Every
invertible change of those physical state coordinates changes both by
the same congruence. Their generalized characteristic polynomial,
normalized by the determinant of the physical metric, is invariant.
Equivalently, the metric-inverse-times-correlator matrix changes by
similarity. Its characteristic coefficients and every trace of a power
are thus invariants of the direct correlator data.

The construction checks this identity exactly under the inherited
invertible integer change of all 23 states. That change mixes native
lengths and the stable and fortuitous directions. No selection of a
preferred state basis is built into the observable.

For completeness, changing a cohomology representative does not create a
second physical harmonic state. If the difference of two harmonic
representatives is an exact state, its squared norm is the pairing of
its primitive with the radial-adjoint action on that difference, hence
zero. Positivity after the finite-colour null quotient makes the two
physical states identical. An arbitrary nonharmonic representative is
not substituted into the physical correlator.

Regular coupling-dependent mixing has an invertible leading change of
these coordinates and therefore obeys the same leading-coefficient
invariance. This statement concerns states already admitted by the
leading harmonic equations; it does not certify their continuation to
finite coupling. Higher-order surviving states could occupy a proper
subspace and require an independently computed physical dictionary.

## 6. Symmetries and interpretation

The local Konishi scalar is an R-symmetry singlet, and its sphere average
is a spatial scalar. It is gauge invariant, neutral and Hermitian. On
the declared flavour fundamental, covariance makes its complete
69-dimensional form the 23-dimensional multiplicity form tensored with
the three-dimensional identity. Those three weights are one symmetry
multiplet, not three independent spectral samples.

The symmetry does not require the multiplicity form to be scalar: the
exact bounds in section 4 prove otherwise. Additional continuous,
discrete and antiunitary symmetries must still be resolved before a
spacing test. The free insertion conserves oscillator number, which
explains its zero entries between different native lengths at this
coefficient. This is not asserted as a finite-coupling selection rule.

The generalized eigenvalues are invariants of a normalized physical
three-point tensor. They are not anomalous dimensions, and the local
Konishi insertion has not been asserted to preserve the supersymmetric
state space or to descend to the full quantum cohomology. Its use here
is the direct-correlator route specified in L-G01.

The preregistered competing hypotheses and coupling limits remain in
[REGISTER.json](REGISTER.json). This exact leading correlator is usable
supporting data. The interacting-survivor completeness prerequisite,
finite-coupling Konishi renormalization, and any actual chaos conclusion
remain separate obligations. No point is awarded by this derivation.
