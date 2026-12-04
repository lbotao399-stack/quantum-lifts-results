# A physical cohomology diagnostic from protected scalar insertions

This packet proposes the **intrinsic-endomorphism** route in unchanged gate
L-G01. It supplies a separated physical source prescription, a descent and
Hermiticity proof, the complete symmetry domain, and a nontrivial exact
protected control. Independent scientific acceptance is required before a
score change. It does not compute a one-sixteenth-BPS target spectrum.

The construction uses the exact physical supercharge and exact physical radial
inner product. It does not identify the published 69 one-loop zero modes with
69 exact states. The one-loop packet itself explicitly excludes that inference.
No ambient cochain projector or truncated differential enters the definition.

## 1. Fixed physical ingredients and normalization

Use undeformed four-dimensional N=4 SYM, the repository's supercharge
`Q = Q_-^4`, and radial conjugation `Q^dagger`. The three scalar letters are the
canonical native scalar coefficients physically identified in
[the physical-block packet](../physical_block_20261124/README.md). Their
colour form is `Tr(T_A T_B)=delta_AB`, and each canonical scalar colour
component has unit leading radial norm. This is the existing normalization,
including the existing factors relating the scalar to the Chang--Yin field.
No operator is rescaled in this packet.

The six protected external probes are the physical quadratic scalar operators

\[
\operatorname{Tr}(\gamma^i\gamma^j),\qquad 1\le i\le j\le3.
\]

They are the holomorphic components of the dimension-two stress-tensor
multiplet. For a simple gauge algebra there is no degree-two multitrace
competitor: every one-letter adjoint trace vanishes. Their definition and
normalization are fixed before the source block or its spectrum is examined.
Each probe obeys the exact physical Ward identity

\[
[Q,\operatorname{Tr}(\gamma^i\gamma^j)(x)]=0.
\]

The radial forms at the protected control point are `2 dim(g)` when `i=j`
and `dim(g)` when `i<j`. These are checks of the inherited scalar normalization,
not factors used to renormalize the observable.

The physical assumptions are the ordinary exact unitary N=4 SCFT, its
nonanomalous superconformal Ward identities, state--operator correspondence,
and the convergent radial OPE with discrete finite-multiplicity spectrum on
the three-sphere. This is not a constructive existence theorem for the SCFT.
It makes no extra assumption identifying a native quantum product with a
physical product; the product is prescribed directly below.

## 2. Complete source and target spaces

The first declared source is the **entire exact physical** Q-cohomology in
USp(4) at

\[
E=9,\quad J_L=1,\quad J_R=0,\quad
SU(3)\text{ highest weight }(1,0),\quad
(R_1,R_2,R_3)=(3,2,2)
\]

with its whole flavour triplet retained and with the selected **left highest
magnetic weight** `m_L=J_L=1`. The other left magnetic weights are not
automatically in this Q-cohomology and are not included by a claimed Lorentz
degeneracy. Equivalently one can use its complete
flavour multiplicity space, because the observable below commutes with SU(3).
This is an exact physical symmetry block, not a chosen native length, an
ansatz, a stable-image block, or a fortuitous subspace. Every exact state with
these charges belongs to the domain. Its exact dimension is not inferred
from the old leading-order dimension 69 and is not claimed here.

For the `ij` probe, the target contains **every exact** cohomology class at
`E=11`, the same Lorentz spin labels and left highest magnetic weight, and
R charges increased by the
charges of `gamma^i gamma^j`. Both flavour summands

\[
(1,0)\otimes(2,0)=(3,0)\oplus(1,1)
\]

are included whenever present. Descendants, native-length mixing, and any
monotone--fortuitous mixing remain present. The operator defined below does
not require either label to be physically conserved.

This domain prescription makes the observable meaningful on the complete
exact block before computing its dimension. An eventual numerical calculation
must certify that complete block and all of these targets; the definition
does not certify a numerical basis or permit substitution of one-loop data.

## 3. Physical multiplication without a coincident-product convention

For a local Q-closed state at the origin, insert one of the fixed protected
quadratic probes on a concentric sphere of radius `r`, with `0<r<1`, and average
the scalar insertion over the **normalized uniform measure** on that sphere.
The measure has integral one; in particular it fixes the unit coefficient of
the ordinary one-scalar chiral product. This is a fixed physical smearing of
one simple local insertion, not an averaging operation on cochain states.

The insertion, origin, and radial bra are separated. There is consequently
no adjustable coincident counterterm in this prescription. The scalar sphere
mode preserves the Lorentz spin labels and magnetic weights, in particular
the Q-selected left highest component. It increases the sum of the
three R charges by two. Every term in its radial OPE therefore has energy at
least the source energy plus two, by the same exact BPS bound
`E >= R1+R2+R3+2 J_L` used throughout the repository.

If a target term has energy `E_target`, its radial coefficient has the power

\[
r^{E_{\rm target}-E_{\rm source}-2}.
\]

All exponents are nonnegative. The constant terms are precisely the terms
in the physical BPS cohomology at the specified target charges; all positive
exponents vanish in the regular limit. OPE convergence at any smaller fixed
sphere and positivity of the radial norm give the limit by dominated
convergence of the radial expansion. There is no negative-power subtraction
and no freedom to add a local operator to that limit.

One may equivalently keep any fixed separated radius and take its
cohomology class. To check this statement directly, a Q-closed vector in a
positive-eigenvalue eigenspace of the unchanged operator `{Q,Q^dagger}` obeys

\[
v=Q\left(\frac{Q^\dagger v}{\text{its positive eigenvalue}}\right).
\]

Thus every positive-exponent term is exact in the full physical complex.
No finite-order or finite-cochain truncation is involved. The zero-eigenvalue
term is annihilated by both Q and its radial adjoint by positivity.

This defines multiplication on **physical cohomology** by the fixed scalar
probe. For clarity the corresponding map is denoted `M_ij` in the following
proof and scripts; this is an observable-map label, not a new field or a new
normalization.

## 4. Exact descent and source freedom

For every separated insertion, the Ward identity gives the literal equality

\[
\operatorname{Tr}(\gamma^i\gamma^j)\,Q\chi
=Q\bigl(\operatorname{Tr}(\gamma^i\gamma^j)\,\chi\bigr).
\]

The probe is bosonic and Q-closed. Therefore it maps closed states to closed
states and exact states to exact states before passing to cohomology. The
sphere integral preserves that equality. Equivalently, pairing with any
target physical BPS bra gives

\[
\begin{aligned}
\langle a|\operatorname{Tr}(\gamma^i\gamma^j)Q|\chi\rangle
&=\langle a|Q\operatorname{Tr}(\gamma^i\gamma^j)|\chi\rangle\\
&=\langle Q^\dagger a|
          \operatorname{Tr}(\gamma^i\gamma^j)|\chi\rangle=0.
\end{aligned}
\]

The target bra is the unique harmonic representative of its exact physical
cohomology class. Uniqueness follows because an exact harmonic vector has
zero norm: `||Q chi||^2=<chi,Q^dagger Q chi>=0`. Existence is the ordinary
unitary superconformal decomposition: all positive `{Q,Q^dagger}` blocks
are the exact pairs just displayed. This identifies the physical quotient
metric; it is not an algorithm applying an ambient harmonic projector.

Changing a source by a Q-exact term leaves the map unchanged. Adding another
nonzero homogeneous completion class changes the physical source class;
it is not a representative ambiguity and is not silently removed. The
observable is defined on all such classes simultaneously. A finite mixing
change of coordinates transforms the physical metric and all insertion
pairings together; its effect is the similarity transformation proved below.
The separated-source prescription therefore addresses the completion freedom
identified in the recent quantum-ring audit without choosing a convenient
completion or presuming that the native tree product is the quantum product.

## 5. The charge-preserving Hermitian observable

Take the adjoint of `M_ij` **between the complete physical cohomology spaces**,
using their positive physical radial forms. Define

\[
\mathcal O=\sum_{i=1}^3\sum_{j=1}^3 M_{ij}^\dagger M_{ij}.
\]

The ordered sum is intentional: it gives coefficient one to each diagonal
probe and coefficient two to each off-diagonal probe. It is the contraction
with the invariant tensor on the symmetric square of the flavour
fundamental. This fixes the observable normalization using the unrescaled
native scalar probes. In particular

\[
\begin{aligned}
\langle u,\mathcal O v\rangle
 &=\sum_{i,j}\langle M_{ij}u,M_{ij}v\rangle,\\
\overline{\langle v,\mathcal O u\rangle}
 &=\sum_{i,j}\langle M_{ij}u,M_{ij}v\rangle,\\
\langle u,\mathcal O u\rangle
 &=\sum_{i,j}\|M_{ij}u\|^2\geq0.
\end{aligned}
\]

Hence the observable exists uniquely on each finite block, is Hermitian,
and is positive semidefinite. Each product and its adjoint have opposite
charge shifts, so it preserves all source charges. If `U` is a unitary flavour
matrix, the probes transform by
`M_ij -> sum_kl U_ik U_jl M_kl`; summing the two unitary identities gives
the same ordered quadratic sum. It consequently preserves the full SU(3)
irreducible block. A scalar probe and scalar smearing preserve Lorentz spin
and its selected magnetic component. This does not assert that all magnetic
components of a left-spin multiplet are Q-cohomology classes.
Fermion parity is also preserved. Other actual commuting symmetries must be
resolved before any spacing analysis, including antiunitary symmetries.

This is an intrinsic cohomology endomorphism because **multiplication first
descends without the radial metric**. Its adjoint is then taken inside that
already defined finite physical cohomology. An arbitrary non-Q-closed neutral
probe would fail the displayed descent identity and cannot be substituted.
No operation on an ambient coefficient matrix can define this observable.

It also does not claim equality to the ordinary unseparated local quartic
operator. That operator includes additional intermediate physical channels.
The observable here is the squared physical **BPS product amplitude** of a
fixed quadratic probe. Its data are extremal three-point functions and exact
physical two-point functions. This distinction is part of the specified
diagnostic, not an unproved native-to-physical identification.

For a complete source basis with physical form `G`, complete target forms
`G_ij`, and the physical insertion maps `M_ij`, its matrix is exactly

\[
G^{-1}\sum_{i,j}M_{ij}^{*}G_{ij}M_{ij}.
\]

Every mixed pairing is retained. Under a source coordinate change `B` and
target changes `C_ij`, the forms and maps become
`B^* G B`, `C_ij^* G_ij C_ij`, and `C_ij^{-1} M_ij B`.
Substitution cancels both copies of every `C_ij` and gives
`B^{-1} O B`. Thus its eigenvalues, including multiplicities, are independent
of operator mixing coordinates. Replacing `G` by the identity without an
actual physical orthonormalization fails this identity.

## 6. Physical simplicity and the prospective chaos question

The insertion is fixed uniformly by a dimension-two single trace, a uniform
scalar sphere mode, and contraction of the full six-component flavour
multiplet. It has no coefficients learned from a target spectrum, no chosen
fortuitous projector, and no state-dependent weight. The cohomology metric is
the physical radial metric, not an adjustable metric. These facts supply the
physical simplicity of this intrinsic diagnostic.

The observable tests the correlations of physical BPS multiplication
amplitudes. It does **not** use the exactly degenerate BPS Hamiltonian and
does not by itself assert black-hole chaos or an energy-level statement.
The complete hypothesis/charge/coupling registration is in [REGISTER.json](REGISTER.json).
It is fixed before evaluating any target eigenvalue. The initial regime is
fixed non-Abelian rank and fixed nonzero weak coupling, with the exact
cohomology taken first. A later weak-coupling limit must control omitted
terms at the actual level-spacing scale; setting the coupling to zero first
is a different, enlarged cohomology and is not the experiment.

The prospective competing possibilities are an integrable/structured
physical product spectrum, or random-matrix correlations after every actual
symmetry is resolved. Both adjacent-gap and a long-range diagnostic will be
needed. A low-dimensional, multiply degenerate, or insufficiently separated
spectrum is inconclusive. Neither a preselected Dyson ensemble nor a
positive chaos result is asserted here. Calibrating power and false-positive
rates is the separate unchanged L-G02 task.

## 7. Exact nontrivial control and independent check

The calibration uses the complete one-scalar **SU(3)** half-BPS block at
degree six. The invariant ring has Hilbert series
`1/((1-t^2)(1-t^3))`, so both the degree-six source and degree-eight product
target are exactly two dimensional. Use the unrescaled bases

\[
\bigl((\operatorname{Tr}X^2)^3,(\operatorname{Tr}X^3)^2\bigr),\qquad
\bigl((\operatorname{Tr}X^2)^4,
      (\operatorname{Tr}X^2)(\operatorname{Tr}X^3)^2\bigr).
\]

This control is the single-component multiplication map
`Tr X^2`; it is not the full six-probe USp(4) target. Exact compact-colour Wick
contractions give

\[
G=\begin{pmatrix}46080&1920\\1920&6800\end{pmatrix},\qquad
G_{\rm product}=\begin{pmatrix}5160960&215040\\215040&277760\end{pmatrix},
\]

\[
G^{-1}G_{\rm product}
=\begin{pmatrix}112&3\\0&40\end{pmatrix},\qquad
\operatorname{Spec}=\{40,112\}.
\]

The matrix is physically Hermitian although it is not symmetric in these
nonorthogonal coordinates. Discarding the first direction would instead
give the false value `277760/6800=3472/85` for the second level. A deliberate
mixed-entry corruption and an incorrect coefficient metric are rejected.

`check_half_bps.py` constructs eight explicit compact-colour matrices and
performs every Wick pairing as a factorial-weighted monomial sum.
[CONTROL_PROOF.md](CONTROL_PROOF.md) and `check_radial_algebra.py` obtain the
same answer from invariant radial differentiation and two exact colour
tensor contractions, without importing those matrices or the Wick code.

```bash
python -B algorithms/physical_diagnostic_20261204/check_half_bps.py \
  --out /tmp/half-bps-wick.json
python -B algorithms/physical_diagnostic_20261204/check_radial_algebra.py \
  --out /tmp/half-bps-radial.json
```

The control is exact at the Gaussian protected normalization used in the
physical packet. Its role is to check the intrinsic observable, physical
metric, full mixing and nondegeneracy; it does not replace the prescribed
genuine one-sixteenth-BPS target, and two levels do not constitute a chaos
sample. No new SU(2), Sp(1), or SO(3) scan is made.

## References and exact limits

- [Chang--Yin, arXiv:1305.6314v2](https://arxiv.org/abs/1305.6314v2): the
  selected supercharge, BPS bound, physical letter conventions and cohomology.
- [Chang--Feng--Lin--Tao, arXiv:2306.04673v2](https://arxiv.org/abs/2306.04673v2)
  and the independently checked physical-block packet: the existing radial
  normalization and the distinction between leading and exact physical states.
- [D'Hoker--Freedman--Skiba, hep-th/9807098](https://arxiv.org/abs/hep-th/9807098):
  the protected quadratic probe and two-/three-point normalization controls.
- [Chen--Lin--Shenker, arXiv:2407.19387v4](https://arxiv.org/abs/2407.19387v4):
  the physical-probe chaos motivation. Their ambient-projection construction
  is not invoked as the definition used here.

The general physical intrinsic-map proof, the Gaussian half-BPS control,
and an eventual exact target spectrum are three different assertions. Only
the first two are supplied. L-G02, L-G03 and later chaos gates remain open.
