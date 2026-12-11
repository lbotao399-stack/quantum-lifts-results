# Independent covariance review of the SO(19) source first image

This review concerns the native tensor construction and its complete
ordered image. It does not assert a nonzero fifth differential, an
all-page decision, or a complete raw finite-relation rank. The source
parameters are the existing `N=19`, `p=10`, `r=5`.

## The actual source is invariant

`first_image_frame.py` instantiates the original source coefficient with
`PfaffianCoefficient(5,2)`. Its scalar coefficient is the fifth power of
the determinant differential on the three rows of the scalar marker
matrix. The rows couple to the three scalar first jets. A scalar linear
change is absorbed into these marker rows, so the resulting source has
scalar determinant character five.

The six single ghost markers consist of three copies of the two dotted
directions. Their full exterior coefficient has dotted determinant
character three. Each of the two additional unmarked mixed paths is the
alternating product of the two ghost first jets, and has dotted determinant
character one. The source therefore has dotted determinant character
`3+2=5`. The scalar and dotted special linear groups both act trivially.

Its native dotted-first weight is `(5,5,5,5,5)`, and it has 25 first-jet
letters. Every multitrace monomial of odd total length contains at least
one odd-length trace. Thus the entire source belongs to the domain of the
published tensor-natural odd-trace primitive; applicability does not
require selecting a term or a Taylor component.

## The primitive commutes with both linear actions

There are five first jets: three even scalar letters and two odd dotted
ghost letters. The second-jet space has dimension

\[
\binom{3}{2}+3\cdot2+\binom{2+1}{2}=3+6+3=12.
\]

These are, respectively, the two-flavour, mixed dotted/flavour, and
two-dotted jets. Their classical images are the 12 independent graded
commutators of first jets. The native tree map is an isomorphism between
these two spaces. Its inverse merge is therefore unique and commutes with
the scalar and dotted linear actions. The native divided-jet convention
is essential: merging two equal odd first jets to lift their commutator
has coefficient two. `raw_reversal_primitive` derives that coefficient
from `Q_letter` and checks the entire ordered commutator identity.

The raw reversal primitive is a sum of these tensor-natural merges along
one positional bubble-reversal sequence. Its tree differential telescopes
to one half of the difference between the original ordered trace and its
graded reversal. Orthogonal transposition makes the graded reversal of
an odd-length trace minus the original trace. The tree differential is
therefore the original trace with coefficient one.

`natural_primitive` sums over all cyclic and reversed presentations,
including stabilizer multiplicities, and divides by twice the trace
length. On multitraces it sums over every odd-length factor, with the
graded prefix signs, and divides by the number of odd-length factors.
All these weights depend only on trace lengths and parities. Scalar and
dotted linear actions preserve those data and commute with every local
merge. The construction is consequently equivariant on the full trace
equivalence class. It is a right inverse of the tree differential on
the first-jet odd-trace ideal, not an idempotent on a physical or Taylor
subspace.

`natural_leading_terms` is the coefficient transpose of this same
operator. Its inverse enumeration divides by the size of each distinct
dihedral orbit after retaining the original stabilizer multiplicity.
It includes repeated even-factor multiplicities and the complete count
of odd-length factors. Replacing this operator with the older
canonical-cut primitive would invalidate the covariance argument.

These facts are visible in
`algorithms/native_solver_20261204/so11_algebra.py`, functions
`raw_reversal_primitive`, `natural_primitive`, `inverse_natural_trace`
and `natural_leading_terms`. The earlier complete generic native checks
are described in `SO11_METHOD.md`; they accompany the tensor argument,
which applies at the present higher scalar degree as well.

## The first quantum operation has the required character

Every monomial of the primitive has one second jet and otherwise first
jets. The native pair rule consumes three flavour slots. Two first jets
have at most two such slots, so a nonzero first quantum action must use
the second jet. If that second jet has a dotted slot, the pair again has
fewer than three flavour slots. Consequently the only contributing pair
is a two-flavour second jet and the complementary scalar first jet.
Both have zero dotted input degree.

On this complete set of possible pairs, the first quantum operation is
exactly the underived flavour-alternating tensor times the dotted
alternating tensor. The flavour tensor removes one copy of each scalar
direction; the dotted tensor inserts one copy of each dotted direction.
The orthogonal colour contractions, including the twisted reconnection,
carry no scalar or dotted indices. Thus the operation has scalar
determinant character minus one and dotted determinant character plus one.
No assumption about arbitrary higher-derivative kernels is necessary for
this particular first image.

Combining the source, primitive and quantum operation gives:

| Stage | Scalar determinant degree | Dotted determinant degree | Letter length |
|---|---:|---:|---:|
| Original polarized source polynomial | 5 | 5 | 25 |
| Tensor-natural classical primitive | 5 | 5 | 24 |
| First quantum image | 4 | 6 | 24 |

The first image is therefore in the full simultaneous scalar and dotted
special-linear invariant subspace of weight `(6,6,4,4,4)`. The source's
permutation characters are odd in both determinant signs, while the
image's are even in both. The relevant native implementations are
`pair_rule` in `fortuity/full/q1.py`, `pair_terms` and `Q1d_multi` in
`q1d_exact.py`, and the orthogonal reconnections called by the latter.

## Why the coordinate frame determines every source coefficient

The full ordered basis retains all 59169 balanced coordinates. Its
simultaneous scalar raising kernel is constructed before imposing any
dotted raising equation. The certified scalar frame has dimension 211
and includes every balanced dotted component of every scalar singlet.

For the source image, the covariance proved above additionally gives
zero under dotted raising. At the balanced dotted weight and equal scalar
degrees, the complete simultaneous raising kernel is the entire
special-linear invariant subspace: a highest-weight vector of these
weights has zero highest weight. Complete rational elimination gives an
injective coordinate frame of that kernel. Reconstructing from all its
free coordinates consequently recovers the entire source image.

This argument does not permit replacing the 56 finite relation rows by
their dotted-invariant pieces. Individual exceptional rows need not be
dotted invariant. Their complete coefficients must still be evaluated on
the full 211-dimensional scalar frame, and the reconstructed source must
be compared there. The source may be evaluated on a smaller certified
frame only because its covariance has been established independently of
that reconstruction.

The frame's dimension is certified without treating a modular rank as an
upper bound. If its modular raising rank is `rank`, rational rank is at
least `rank`. The explicitly reconstructed rational kernel has
`input_dimension-rank` columns with distinct unit free coordinates, and
every original integer raising equation annihilates them. This gives the
matching upper bound. The six-character calculation is an additional
independent dimension check.

## Reusing permutations does not lose parent contributions

The parent inventory must contain every inverse orthogonal reconnection
incident on the retained source-frame coordinates. A flavour permutation
and dotted exchange send a parent to its canonical orbit representative
with a native orientation sign. Its source coefficient acquires that
orientation sign times the fifth determinant characters. Transporting the
first quantum action back acquires the same orientation sign times the
quantum determinant characters. Their product is one: both orientation
signs square to one, and both determinant exponents become even.

It is therefore correct to evaluate the quantum action once per orbit
and sum the inverse-transformed action for **every original parent**.
`first_image_frame.py` stores those inverse transformations. A negative
source-character stabilizer proves the source coefficient is exactly
zero. This is reuse of equal contributions, not replacement of a native
cochain by an averaged state.

One further exact zero is available before any quantum evaluation:
the unique second jet in the tensor-natural primitive always belongs to
an even-length trace, obtained by shortening an odd-length trace. An
inverse parent with that jet in an odd-length trace has zero source
coefficient. The full parent inventory and the number removed by this
proved zero must remain recorded. The inherited `parents` function has
`active_even=True` by default, so the earlier direct coordinate controls
already used this proved zero during parent generation. The final source
packet instead requests `active_even=False`, preserves every raw inverse
parent and records the odd-active-trace zeros explicitly. This changes
the reported inventory, not the nonzero mathematical contributions.

## Independent complete joint-frame execution

`verify_joint_frame.py` imports neither producer frame module. It
authenticates the separately reviewed 211-column scalar packet, retains
its complete 59169-word universe, and reconstructs all raising actions
with its own insertion-order exterior signs. A dotted replacement that
puts two identical odd first jets in one trace vanishes exactly.

The checker verifies all 138681 rational scalar/dotted raising equations
encountered on the 152 stored columns, and the complete 152-coordinate
identity matrix. On the entire 211-column scalar kernel it obtains
dotted raising rank 59 modulo the independent prime 1000033. Its separate
integer generating-function calculation gives

\[
27101-23905-23905+19117+17483-15832=59
\]

for the scalar-singlet character at dotted weight `(7,5)`. Thus the joint
dimension is exactly `211-59=152`. The 234 signature blocks cover all
59169 native ordered coordinates. The receipt is
`joint-frame-review.json`; this frame acceptance does not evaluate the
source first image or any finite relation.

## Acceptance boundary

The covariance and complete-frame reduction are valid under the pinned
native normalization. A complete claim about the first image still
requires execution of the whole inverse-parent pass, exact reconstruction,
all 56 relation rows on the full scalar frame, and their complete rational
comparison. A few coordinates, a Cartan evaluation, a bilinear minor, or
an imposed invariant reconstruction alone cannot establish that result.
Every later obstruction, homogeneous correction freedom and descended
pairing remains a separate gate.
