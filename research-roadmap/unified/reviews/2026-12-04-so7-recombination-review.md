# Independent review: the complete leading SO(7) recombination channel

Date: 2026-12-04, Asia/Shanghai.

## Verdict

The scientific acceptance conditions of **L-F04** are satisfied by
`algorithms/so7_recombination_20261204/`, at the explicitly stated first
nonzero perturbative order. This conclusion uses the channel-specific
physical-current argument below in addition to the positive formal
differential. It does not assume an untwisted comparison theorem for
arbitrary channels. The completed frozen-source replay and all 27 recorded
source/output hashes have been checked. Its mode is explicitly
`stored-frame replay with complete independent Wick recomputation`; it
recomputes every raw Wick entry and all scientific channel calculations.
The execution receipt SHA-256 is
`fda975504d2b2dd9e5274f93f637b5a3daf84990d7a57a33348396a8091b54a2`.

The separate `so7_recombination_independent_check.py` imports neither the
channel solver nor its harmonic construction. Its receipt records **12,119
exact checks**, including exact positive-semidefinite elimination of all
nine full Gram forms. The package's independent C++ covariance-graph
traversal additionally reproduces every raw Wick matrix, using a different
algorithm from the main union-find engine. Neither a coefficient dual nor
a chosen pair of operator representatives replaces the physical form.

## 1. Completeness and the actual finite-rank class

The source has stable dimension 34, incoming rank 16 and outgoing rank 18:
its stable cohomology is zero. The SO(7) Gram rank is 33 and its entire
simultaneous physical kernel has dimension one. The nonzero source is
therefore fortuitous, rather than a stable class given a new label.

All physical charge/length slots in the declared SU(3)-singlet,
dotted-spin-zero symmetry sector were required during review and are now
present. Other SU(3) or dotted-spin representations cannot mix with this
sector because the chosen supercharge commutes with these symmetries.

| Source length | Source harmonic dimension | Target length | Target harmonic dimension |
|---:|---:|---:|---:|
| 5 | 0 | 6 | 1 |
| 6 | 2 | 7 | 0 |
| 7 | 0 | 8 | 2 |
| 8 | 1 | 9 | 0 |

The complete first map preserves length and has rank one. In particular,
the two source length-six classes have zero induced image in the
length-six target; all derivative-capable input columns are included.
The source length-seven calculation retains all 107 predecessor columns,
and the source length-six calculation retains all 52 predecessor columns.
All quantum maps descend through finite radicals and annihilate every
classical boundary when paired with target harmonics.

The target length-eight incoming space has all 89 columns, its physical
dimension is 40, and its incoming rank is 38. The resulting two-dimensional
harmonic space is fully retained. The special-generator Gram matrix on
that whole space has rank one. The actual quantum image lies in its
kernel and all six special-supercharge actions on that image have exact
norm zero. The remaining length-six harmonic class has a strictly
positive special-generator image norm. Thus the whole three-dimensional
physical target cohomology contains exactly one superconformal-primary
line, and that line is the recombining partner.

## 2. The physical-current comparison is sufficient in this channel

The quadratic SO(7) control fixes the physical supercharge in the same
`tr(T_A T_B)=delta_AB` convention:

\[
[g_{\rm YM}]Q_{\rm physical}=Q_0/(4\pi),\qquad
[g_{\rm YM}^2]Q_{\rm physical}=-iQ_1/(32\pi^2).
\]

The compact covariance has coefficient one half and adjoint Casimir five.
The complete control has source form `21 I_3`, target form
`diag(105/4,21)`, classical row `(2,2,2)`, and quantum row
`(-10,-10,-10)`. The division of the inherited reconnection rule by two is
required by this covariance; it is not an optional normalization change.

The extension to the eight-letter source is not justified merely by
reusing that number. The Noether current is quadratic plus an order-g
cubic term. At order g squared, the possible connected interaction
contents are two cubic vertices, one cubic vertex with the cubic current,
or one quartic vertex. Connectivity leaves at most four external legs in
each case. A length-preserving action on seven scalars and one matter
fermion must therefore be the local two-input/two-output operation
`psi_i phi^i -> lambda lambda`.

The contracted dotted-gaugino output is symmetric in its two adjoint
colour indices. The two structure constants supplied by these diagrams
then reduce, by Jacobi and that symmetry, to the single tensor
`f_ACE f_BDE + f_ADE f_BCE`. The antisymmetric-output alternative vanishes.
Its nonzero contracted quadratic control fixes its coefficient and phase.
All choices of input slots, including different traces, are retained by
the native rule. Disconnected spectator renormalizations multiply a
vanishing free-supercharge action and provide no additional first map.

There was a genuine possible omission to address: a length-six source
could otherwise feed the length-eight target through a one-input/three-
output action. Its only dimension/charge candidate is `D lambda -> phi^3`.
The independent on-shell jet is the symmetric dotted-spin-one component
`D_{+(dot_alpha}lambda_{dot_beta)}`. The chosen left supercharge has dotted
spin zero and three scalars have dotted spin zero, so this local map is
forbidden. The antisymmetric derivative is the fermion equation of
motion. Spectator contractions cannot create a missing local Lorentz
intertwiner. The same argument excludes the corresponding other
length-raising entries. A three-input/one-output action from the
eight-letter source leaves at least four scalar spectators and cannot
reach the pure-gaugino length-six target.

A local current-source product counterterm would need dimension
`7/2+17/2-4=8` and target R-charge sum nine. The elementary bound
`E >= R_1+R_2+R_3` excludes it; derivative contacts require smaller
dimension. Current improvements have no sphere charge. BRST-exact terms
vanish between separated gauge-invariant states, and equation-of-motion
terms reduce to the excluded contacts. These arguments concern the
ordinary current acting on nonchiral radial bras, not just a chiral
vacuum Ward identity. Together they establish the required physical
lift of this alternative channel independently of naming its formal
differential.

## 3. All mixing relevant to the first nonzero norm is retained

The exact part of the quantum image is removed using the full target
classical preimage. Its complete homogeneous family has dimension 51.
The corresponding target radial correction has exactly the two finite
radical freedoms and no omitted physical kernel. The free-metric minimal
solution is only a specified member of these affine families.

An explicit finite order-g physical metric is unnecessary for the stated
leading consequence. For tree harmonics, `Q0 h_s=0` and the target bra
annihilates every `Q0` image. In the coefficient of g squared, an order-g
source change produces such an image, an order-g target change multiplies
`Q0 h_s`, and the order-g metric term also multiplies `Q0 h_s`. Every one
of these contributions therefore vanishes. The same conclusion follows
for the radial adjoint from its two metric-variation terms. This proves
invariance of the first induced physical map and its norm under the
uncomputed representative and metric changes. It does not claim an
all-order renormalized operator basis.

The independently reproduced exact norm ratio is

\[
\frac{3539093089451674735243635697188864000/37}
 {19610127663271065008229596184576000}
=\frac{42437503085796}{8700415273343}.
\]

The full two-dimensional target metric and its radial adjoint, rather
than an ordinary coefficient norm, give this number.

## 4. Parent, short partners, phase and energy

Replace the sole matter fermion in the exported source by its CFLT
anti-scalar, preserving every coefficient and the signs
`(psi_1,-psi_2,psi_3)`. The result is an explicit eight-scalar parent of
energy eight, spins zero and R-charges `(2,2,2)`. The three positive SO(6)
roots not already imposed by the SU(3) equations vanish as trace
polynomials. All scalar constituents are free superconformal primaries.

The literal CFLT transformation gives
`Q_+^4(parent)=i O_f`. No square-root factor is present. This phase was
corrected during review and is now in both the code and its refreshed
receipt. Each source monomial contains exactly one matter fermion; its
replacement by the anti-scalar preserves every Wick contraction and
elementary norm. Thus the free parent and source norms are equal.

The parent is `A2 Lbar[0;0]_8^(4,0,0)` and the partner is
`B1 Lbar[0;0]_9^(6,0,0)`. The left and right long bounds of the parent
are eight and four. Only the left bound is saturated. The two-sided
recombination rule therefore contains exactly these two short multiplets:

\[
L\overline L[0;0]_{8+\gamma}^{(4,0,0)}
\longrightarrow
A_2\overline L[0;0]_8^{(4,0,0)}
\oplus B_1\overline L[0;0]_9^{(6,0,0)}.
\]

The primary-source norm ratio is `1+gamma/2`, and the source's shortening
norm is `gamma/2`. Matching their product to the physical quantum map
gives, in the unchanged coupling convention,

\[
[g_{\rm YM}^2]\gamma=0,\qquad
[g_{\rm YM}^4]\gamma
=\frac{1}{512\pi^4}\frac{42437503085796}{8700415273343}
=\frac{10609375771449}{1113653154987904\pi^4}>0.
\]

This is the complete leading normalized recombination calculation asked
for by L-F04. Requiring every finite-coupling primary counterterm would
add an all-order condition absent from that test; the displayed
invariance argument supplies the order actually needed here.

## Primary sources checked

- Chang--Feng--Lin--Tao, [2306.04673v2](https://arxiv.org/abs/2306.04673v2),
  (3.1), (3.13), and Appendix D: pinned physical field and charge convention.
- Córdova--Dumitrescu--Intriligator,
  [1612.00809v1, (2.54)](https://arxiv.org/html/1612.00809v1#S2.SS2.SSS4):
  the complete two-sided N=4 recombination rule.
- Kibe--van Leuven--Mathieson,
  [2610.22332v3, Appendix D](https://arxiv.org/html/2610.22332v3#A4):
  the six free special-supercharge actions on scalar/gaugino letters.

The new harmonic source, its physical metric, its target mixing and the
numerical norm ratio are independently computed repository results; none
is imported from those papers.
