# SO(7): a normalized fortuitous first-differential channel

## Status and exact scope

This is a candidate **L-F04** packet for independent physical review. It does
not change any roadmap status. The computations establish the complete
leading free-radial-form channel and its candidate superconformal parent and
partner. Section 8 isolates the remaining physical-review issue rather than
identifying a formal differential with a physical anomalous dimension by
definition.

The calculation uses the existing CFLT operator and coupling normalization
of `../physical_block_20261124/`, including
`tr(T_A T_B)=delta_AB`. No trace, elementary-field, or supercharge
normalization is changed. The group is SO(7), not a rank-one test.

The starting physical channel is the one discussed by
[Choi--Lee, 2511.09519v1, section 3](https://arxiv.org/html/2511.09519v1#S3)
and [Kibe--van Leuven--Mathieson, 2610.22332v3, Appendix D](https://arxiv.org/html/2610.22332v3#A4).
Their non-Coulomb target is lifted from a finite-rank fortuitous source.
Here the source and its norm are obtained by solving every native harmonic
equation; the 21-term source in Choi--Lee is not assumed to be harmonic.

## 1. Complete native spaces and finite relations

The imported `native.py` enumerates every cyclic/reversal trace word at the
specified weight and length and solves all simultaneous SU(3) and dotted
SU(2) raising equations over the integers. It imposes no ansatz on trace
shape, number of traces, derivative placement, or predecessor fermion count.

| Space | Native weight | Length | Raw traces | Stable highest dimension | SO(7) dimension |
|---|---|---:|---:|---:|---:|
| Source predecessors | `(0,0;3,3,3)` | 7 | 918 | 29 | 29 |
| Source | `(0,0;3,3,3)` | 8 | 936 | 34 | 33 |
| Source successors | `(0,0;3,3,3)` | 9 | 237 | 18 | 16 |
| Target predecessors | `(1,1;2,2,2)` | 7 | 2538 | 89 | 89 |
| Target | `(1,1;2,2,2)` | 8 | 848 | 41 | 40 |

The 29 source predecessors include all 28 two-fermion directions and the
one bosonic direction. The 89 target predecessors include all 31 one-fermion
and all 58 three-fermion directions. Their images are not replaced by a
selected set of convenient relations.

The physical form is the exact free Wick form. All finite relations are
the radical of this positive form. The source incoming and outgoing maps
have stable ranks 16 and 18; therefore the stable source cohomology is
`34-16-18=0`. At SO(7) the source harmonic dimension is one. This proves the
finite-rank nature of this class. The target has two harmonic directions,
and its entire incoming image has rank 38.

The first quantum map annihilates the entire source radical in the target
finite quotient. Its harmonic target projection annihilates every source
incoming column. These two checks are necessary for a well-defined induced
first differential; neither is inferred from a nonzero raw pair-rule image.

At the same physical source charges, the other allowed native weights and
lengths are `(1,1;2,2,2),7`, `(2,2;1,1,1),6`, and `(3,3;0,0,0),5`.
At the physical target charges they are the same weights with lengths one
higher. The first quantum coefficient preserves length, whereas the tree
coefficient raises length by one. `complete_charges.py` computes every one
of these slots, including all 107 predecessor columns at source length
seven and all 52 at source length six. The complete result is

| Source length | Source harmonic dimension | Target dimension at same length | Induced first-differential rank |
|---:|---:|---:|---:|
| 5 | 0 | absent | 0 |
| 6 | 2 | 1 | 0 |
| 7 | 0 | 0 | 0 |
| 8 | 1 | 2 | 1 |

The length-nine target harmonic dimension is zero. Thus the whole physical
charge map has harmonic dimensions three to three and rank one. The
length-six pure-glueball class has no first incoming image; this is checked
with the complete derivative-capable first-quantum action, not inferred
only from a Cartan restriction. Every first-quantum length block kills the
entire radical and every tree incoming direction after target harmonic
projection. The different lengths have zero free Wick pairing. This does
not assert that their higher-order metric mixing vanishes.

All four source slots have exactly one unit of jet excess. A nonzero first
quantum pair must carry all three flavour indices. Therefore its two inputs
must be the undifferentiated matter fermion and the complementary scalar;
a derivative-bearing first or second jet cannot supply the required
flavour degree. The script checks this on every source word before applying
the derivative-capable rule. Consequently all physically active pair
coefficients in the whole charge block are covered by the same quadratic
SO(7) calibration; no unverified derivative-dependent normalization enters.

## 2. Exact physical metric and independent verification

The compact SO(7) generators are

\[
 T_{ab}=\frac{i}{\sqrt2}(E_{ab}-E_{ba}),\qquad a<b,
 \qquad\operatorname{tr}(T_{ab}T_{cd})=\delta_{ab,cd}.
\]

Their covariance is

\[
 \sum_A(T_A)_{ij}\overline{(T_A)_{kl}}
 =\frac12(\delta_{ik}\delta_{jl}-\delta_{il}\delta_{jk}).
\]

`wick.cpp` expands every covariance choice and counts the colour loops by
union-find. The independent `wick_independent.cpp` instead builds the index
graph and traverses connected components using bit sets. `independent.py`
recomputes **every raw matrix** for all nine spaces and compares every
stored raw hash as well as every rational Gram entry. It also recomputes
all six special-generator null-image norms. Its separate compact-generator
calculation verifies all `7^4=2401` covariance entries and all `21^2=441`
entries of the adjoint Casimir contraction.

All intermediate colour integers fit signed 64-bit arithmetic: the largest
length is nine, the largest identical-letter matching count is 216, and
`216*2^9*7^9 < 2^63`. Polynomial coefficient contractions and all quotients
use arbitrary-precision integers and rational numbers.

## 3. Complete SO(7) physical normalization control

The separate quadratic channel in `calibration.py` retains all three
`Tr(phi^i psi_i)` sources, the scalar cubic target, and the dotted-gaugino
bilinear. The possible one-letter derivative alternative vanishes by the
simple gauge algebra. In the same polynomial convention as the existing
F03 calculation, the complete matrices are

\[
 G_{\rm source}=21 I_3,\qquad
 G_{\rm target}=\begin{pmatrix}105/4&0\\0&21\end{pmatrix},
\]

\[
 Q_0=\begin{pmatrix}2&2&2\\0&0&0\end{pmatrix},\qquad
 Q_1=\begin{pmatrix}0&0&0\\-10&-10&-10\end{pmatrix}.
\]

The imported trace reconnection uses completeness coefficient one. The
SO(7) calculation divides it by two, precisely to reproduce the displayed
compact-generator covariance. Its adjoint Casimir is five. The complete
classical radial adjoint has first column `(5/2,5/2,5/2)` and second column
zero, giving the Konishi coefficient `15*g_YM^2/(8*pi^2)`.

The physical conversion, inherited from the CFLT current and normal-product
calculation and now calibrated in the same SO(7) generators, is

\[
 [g_{\rm YM}]Q_{\rm physical}=\frac{Q_0}{4\pi},\qquad
 [g_{\rm YM}^2]Q_{\rm physical}=-\frac{iQ_1}{32\pi^2}.
\]

The independent point-split residue gives

\[
 2\frac{128}{g_{\rm YM}^2}
 \left(\frac{g_{\rm YM}^2}{64\pi^2}\right)^2
 \pi^2\frac12\,5=\frac{5g_{\rm YM}^2}{32\pi^2}.
\]

This is the covariantly contracted bilinear coefficient; the factor of two
between it and the ordered native gaugino trace is retained. The physical
protected target is `(i*g_YM/(2*pi),1)` and the Konishi target is
`(1,5*i*g_YM/(8*pi))`; their exact physical pairing vanishes.

The extension from the quadratic calibration to this eight-letter
descendant follows from local current power counting, not from a chiral
vacuum expectation value. In canonical fields the Noether current has a
quadratic term at order one and a cubic term at order `g_YM`. The action has
cubic vertices at order `g_YM` and quartic vertices at order `g_YM^2`.
Every connected current diagram at order `g_YM^2` is therefore in one of
the following three classes:

| Current and interaction vertices | Total legs | Minimum internal lines for connectivity | Maximum external legs |
|---|---:|---:|---:|
| Quadratic current and two cubic vertices | 8 | 2 | 4 |
| Cubic current and one cubic vertex | 6 | 1 | 4 |
| Quadratic current and one quartic vertex | 6 | 1 | 4 |

Contractions with additional internal lines only reduce that bound.
Disconnected spectator renormalizations multiply the vanishing free
supercharge action on the source letters. Thus the length-preserving
nonzero coefficient has at most two input and two output letters. Charge,
dimension and Lorentz covariance select precisely `psi_i phi^i -> lambda
lambda` on `7 phi + 1 psi`. A single primary input cannot produce three
primary outputs, since its dimension is at most `3/2`. The unique
contracted gaugino pair is symmetric in its two adjoint colour indices.
At this order the colour tensor contains two structure constants; Jacobi
then leaves only the symmetric combination

\[
 f_{ACE}f_{BDE}+f_{ADE}f_{BCE}.
\]

The alternative `f_{ABE}f_{CDE}` vanishes against the symmetric output.
The complete SO(7) quadratic calibration fixes the remaining overall
coefficient, phase and Fierz factor. Every other field is a spectator, and
choosing the two input slots includes slots on different traces. Thus no
cross-trace interaction is omitted by applying the calibrated pair rule.

The only possible cross-length entry into the length-eight target would
come from a length-six source by a one-input/three-output term. Its largest
single-letter dimension is `5/2`, a first derivative of a gaugino. The
dimension/charge candidate `D lambda -> phi phi phi` is forbidden by
dotted Lorentz spin: the retained on-shell jet is
`D_{+(dot_alpha}lambda_{dot_beta)}`, of dotted spin one, whereas three
scalars have dotted spin zero. The left supercharge has dotted spin zero.
The antisymmetric derivative is the fermion equation of motion, not an
additional independent letter. The other second-jet letters have too
small a dimension. The same local spin argument excludes the putative
length-seven to length-nine and length-five to length-seven entries.
In the reverse length-eight to length-six direction,
a three-input/one-output term leaves at least four scalar spectators and
cannot produce the pure-gaugino target. Thus the physical leading map
does not acquire cross-length entries hidden by the native calculation.

A current--source local contact counterterm would require an operator of
dimension `7/2+17/2-4=8` with target charges `R=(3,3,3)`. Such an operator
does not exist: the elementary-field inequality `E >= R_1+R_2+R_3=9`
excludes it. Derivative contacts require still smaller dimension.
Identically conserved current improvements have no sphere charge.
Gauge-fixing and BRST-exact additions vanish between separated
gauge-invariant states. Equation-of-motion insertions reduce to contacts
at their insertion points; the same dimension bound excludes a new
current--source contact, and the native on-shell letters already impose
the free equations of motion. Finite order-g changes of the source
normal product contribute a tree-exact term, whose full image is retained
below. This argument concerns separated radial matrix elements, including
nonchiral bras, rather than only protected vacuum expectation values.

## 4. Full harmonic mixing and normalized induced map

All bases and coefficients are exported, without floating-point numbers,
in `source.json.gz`, `target.json.gz`, and `channel_receipt.json`.
The primitive source column in the 34-row stable frame is the exported
`fortuitous_source_primitive_coefficients`. Its source polynomial is also
stored directly. The target polynomial is the full free-metric harmonic
projection of the first quantum image.

The source harmonic form is one-dimensional. In the two exported harmonic
target columns the exact metric and map are

\[
 G_{\rm target,harmonic}=
 \begin{pmatrix}
734566358946420000&226590197950116000\\
226590197950116000&155882168939296800
\end{pmatrix},
\]

\[
 d_1=
 \begin{pmatrix}
 -974974429868544/3042325\\
 641692354352256/608465
 \end{pmatrix}.
\]

The actual free norms of the source and its harmonic image are

\[
 \langle O_f,O_f\rangle_0
 =19610127663271065008229596184576000,
\]

\[
 \langle d_1O_f,d_1O_f\rangle_0
 =\frac{3539093089451674735243635697188864000}{37}.
\]

Consequently the only nonzero squared singular value is

\[
 \frac{\langle d_1O_f,d_1O_f\rangle_0}{\langle O_f,O_f\rangle_0}
 =\frac{42437503085796}{8700415273343}.
\]

The radial adjoint and the orthogonal surviving target direction are
computed with the full two-dimensional metric, not a coefficient dual.
The squared Laplacian equals this rational number times the Laplacian.

The receipt also solves the full length-seven tree preimage of the exact
part of the quantum image. It exports all 51 homogeneous kernel columns,
then supplies the free-metric minimal solution. Its physical source
coefficient is `i*g_YM/(8*pi)` times that solution. The complete length-nine
scalar target correction is exported with coefficient
`-i*g_YM/(8*pi)`; its two null freedoms are the entire finite radical. These
are exact tree/quantum block-decoupling coefficients. The free-metric
minimal representative is a specified choice inside the full family,
not a claim that the finite order-g physical two-point metric is diagonal.

The leading physical matrix element does not require that metric correction.
For any two tree-harmonic states, the coefficient of `g_YM^2` is

\[
 [g_{\rm YM}^2]\langle h_t,Q_{\rm physical}h_s\rangle
 =-\frac{i}{32\pi^2}\langle h_t,Q_1h_s\rangle_0.
\]

The order-g metric term multiplies `Q_0 h_s=0`; an order-g source change
contributes `Q_0` of that change, which pairs to zero with `h_t`; an order-g
target change multiplies `Q_0 h_s=0`. This proves invariance under all
the saved homogeneous freedoms and any order-g physical metric change.
Equivalently, expanding the radial adjoint using `G=G_0+g_YM G_1`, its two
additional order-g-squared terms have the algebraic form

\[
 G_0^{-1}Q_0^*G_1-G_0^{-1}G_1Q_0^{\dagger_0}.
\]

Both vanish between tree-harmonic projections. Consequently the complete
free-radial induced map and its adjoint determine the first nonzero
recombination norm without an unsupported claim about higher-order
normal-product orthogonality.

## 5. Explicit parent and all required short partners

Use the exact exported source polynomial. In CFLT physical fields, replace
its sole `psi_i` by `bar(phi)_i` with the same coefficient in every term.
This is an explicit eight-scalar operator, and defines its scalar parent
without a new normalization. The native `(23,13,12)` fermions correspond to
`(psi_1,-psi_2,psi_3)`; the same signs are used for the three anti-scalars.

The parent quantum numbers are

\[
 E=8,\qquad (J_L,J_R)=(0,0),\qquad(R_1,R_2,R_3)=(2,2,2).
\]

All elementary scalar fields are free superconformal primaries, so all
free special-supercharge and special-conformal generators annihilate this
normal product. Its SU(3) singlet condition is inherited from the complete
native highest equations. The other three positive SO(6) roots act as
`phi_i d/d bar(phi)_j - phi_j d/d bar(phi)_i`; their three polynomial images
vanish identically, before any finite-rank quotient.

The CFLT transformations, [2306.04673v2 (3.1), (D.3)](https://arxiv.org/pdf/2306.04673v2), give
`[Q_+^4,bar(phi)_i]=Psi_{+i}=i psi_i`. Thus

\[
 Q_+^4(\text{scalar parent})=i O_f,
 \qquad \|\text{scalar parent}\|_0^2=\|O_f\|_0^2.
\]

The quantum image has

\[
 E=9,\qquad(J_L,J_R)=(0,0),\qquad(R_1,R_2,R_3)=(3,3,3).
\]

The only potentially nonzero free special-supercharge actions replace a
dotted gaugino by a scalar. All six actions are evaluated on the complete
harmonic target. Each image has 243 raw trace terms and exact SO(7) norm
zero. This verifies physical primary conditions in the full finite quotient,
rather than only in a chiral or Cartan quotient. All remaining special
actions vanish on its elementary letters. Its Lorentz and SU(3) highest
conditions are already included in the frame construction.

The special-generator equation is also evaluated on the **entire**
two-dimensional length-eight target cohomology. Its Gram matrix has rank
one. Hence this block contains exactly one superconformal-primary line,
and the quantum image is that line. This supplies the complete mixing
decision between the two target classes, not only a primary check on a
guessed monotone representative.

The remaining length-six pure-glueball harmonic class has a strictly
positive special-generator image norm. Since free special generators
preserve length, it cannot cancel a length-eight image. Thus the entire
three-dimensional physical target cohomology has exactly one
superconformal-primary line, namely the recombining partner.

In the standard convention where the left supercharge is SU(4) `(1,0,0)`,
the parent and partner belong to

\[
 A_2\overline L[0;0]_{8}^{(4,0,0)},\qquad
 B_1\overline L[0;0]_{9}^{(6,0,0)}.
\]

The left unitarity bound is `2+(3*4)/2=8`; the right bound is
`2+4/2=4`. Only the left bound is saturated. Therefore there is exactly
one required additional short multiplet in this recombination, not the
four-part decomposition of a multiplet saturating both bounds. The
complete two-sided rule is
[Córdova--Dumitrescu--Intriligator, 1612.00809v1, (2.54)](https://arxiv.org/html/1612.00809v1#S2.SS2.SSS4):

\[
 L\overline L[0;0]_{8+\gamma}^{(4,0,0)}
 \longrightarrow
 A_2\overline L[0;0]_{8}^{(4,0,0)}
 \oplus B_1\overline L[0;0]_{9}^{(6,0,0)}.
\]

Complex conjugation supplies the separate conjugate channel. It does not
add another short partner to the displayed left-chiral channel.

## 6. Leading energy consequence and its perturbative order

CFLT's algebra has
`2{Q_-^4,S_4^-}=D-2J_L-R_1-R_2-R_3`. On the source descendant its
right-hand side is precisely the parent's anomalous dimension. On the
parent the `Q_+^4` norm factor is `1+gamma/2`. Thus the double-descendant
norm divided by the parent norm is

\[
 \frac{\gamma}{2}\left(1+\frac\gamma2\right).
\]

At the first nonzero coefficient, the physical quantum map instead gives

\[
 \frac{g_{\rm YM}^4}{1024\pi^4}
 \frac{42437503085796}{8700415273343}.
\]

Matching those coefficients gives the candidate leading physical result

\[
 [g_{\rm YM}^4]\gamma
 =\frac{10609375771449}{1113653154987904\,\pi^4},
 \qquad [g_{\rm YM}^2]\gamma=0.
\]

This is a coefficient at order `g_YM^4`. No all-order energy formula is
claimed. The number is derived from the physical normalization and radial
form; the formal label `d_1` is not equated with a dilatation loop order.

## 7. Reproduction

From the repository root, run the following scripts sequentially:

The consolidated cold regeneration, including the independent implementation,
is `python algorithms/so7_recombination_20261204/reproduce.py --full`.
It invalidates any old execution success receipt before starting and hashes
all imported sources, current code and regenerated exact outputs.

```bash
python algorithms/so7_recombination_20261204/build.py
python algorithms/so7_recombination_20261204/channel.py
python algorithms/so7_recombination_20261204/complete_charges.py
python algorithms/so7_recombination_20261204/primary.py
python algorithms/so7_recombination_20261204/calibration.py
python algorithms/so7_recombination_20261204/independent.py
```

The imported native combinatorics are the existing physical-block code and
its pinned `fortuity` runtime. The only newly compiled sources are the two
SO Wick engines. Shared libraries and Python caches are reproducible build
products rather than scientific evidence.

## 8. Independent-review boundary

The exact finite-rank harmonic map, positive free norms, compact SO(7)
normalization control, leading primary conditions, and two-sided
representation-theoretic partner count are provided. All raw Wick matrices
have a second algorithmic check.

Two physical arguments must be reviewed rather than silently assumed:

1. The current-diagram, colour and contact analysis in section 3 extends
   the calibrated local pair operation to this eight-letter descendant.
   A chiral-vacuum Ward identity alone would not suffice for the nonchiral
   radial bras used here.
2. The leading normalized recombination map and primary identification
   suffice for the requested perturbative multiplet calculation. The full
   order-g metric correction and every finite-coupling primary counterterm
   have not been independently computed. Section 4 proves that they do
   not affect this first nonzero harmonic map and energy coefficient.
   This packet does not claim higher-order composite operators.

If either item is required beyond the stated leading-order physical
calculation, L-F04 remains open. This packet must not be scored merely
because its exact formal first differential is positive.
