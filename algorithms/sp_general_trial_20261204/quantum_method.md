# Generic native Sp quantum completion

This is generic preparation, with numerical controls only at the already
known Sp3 rank. No Sp4 space, dimension, rank, source coefficient or lift
decision is computed here. The code supplies the native perturbative
spectral-sequence calculation. It does not assert an untwisted physical
energy, instanton statement or a new protected family.

## Native definitions and exact order bounds

The repository's weight order is
`(z_plus, z_minus, theta1, theta2, theta3)`. The native letter `(a,b,S)` is
`partial_plus^a partial_minus^b C_S/(a! b!)`; the defining Sp trace and all
published coupling coefficients are unchanged. Undifferentiated gauge
ghosts are excluded from the relative complex. Every letter therefore
uses at least one Taylor or odd slot.

The pinned action has the exact profile

\[
Q_r:(a,b,c_1,c_2,c_3;L)\longmapsto
(a+r,b+r,c_1-r,c_2-r,c_3-r;L+1-r).
\]

The order-r correction to an operator of the displayed input profile has
length `L-r` and the displayed shifted weight. An order-r incoming source
has profile

\[
(a-r,b-r,c_1+r,c_2+r,c_3+r;L-1+r).
\]

Consequently the complete outgoing correction order is at most
`min(c1,c2,c3)`, and every possible incoming leading order is at most
`min(a,b)`. These are charge exclusions, not derivative truncations.

A bare order-r kernel contracts r+1 letters and requires r copies of each
of the three odd flavours. These premises are the pinned all-loop
superfield-kernel statement, specifically Proposition `b-00210`, Lemma
`b-00213`, the product in `eq-graviton-odd-factor` and its n+1 contracted inputs, not an inference
from the first two kernels alone. The contracted letters can use at most

\[
(a+b+c_1+c_2+c_3)-(L-r-1)
=r+1+(a+b+c_1+c_2+c_3-L)
\]

slots. Its necessary conditions are therefore

\[
3r\le r+1+(a+b+c_1+c_2+c_3-L),\qquad
2r\le1+(a+b+c_1+c_2+c_3-L),\qquad
r\le\min(c_1,c_2,c_3).
\]

The same bound holds on every cochain, every finite-colour identity and
every homogeneous correction. The excess
`a+b+c1+c2+c3-L` is unchanged along correction chains and decreases by one
under every differential. Thus excess-two operators and their corrections
use only Q0 and Q1. Their incoming cochains have excess three and can use
Q2 as well. An induced second or third differential is not excluded by
the bare-kernel bound: its lower corrections still have to be solved.

At a fixed representation, increasing the existing `z_minus` weight by
one increases `z_plus` by one and decreases all three flavour weights by
one. The finite range ends when a flavour weight becomes negative. This
gives the complete finite strip used by `quantum_verify.py`; no derivative
cutoff is fitted to a candidate.

## Immutable native kernels

`quantum_inputs.py` extracts only three code files from repository commit
`9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`:

| File | SHA256 |
|---|---|
| `algorithms/so7_cartan_target_20261118/native/q1_sp.py` | `05fe5d72df92c6441b881a0237486ade74b40f31052447e37480e143a33fee99` |
| `algorithms/so7_cartan_target_20261118/native/q1d_sp_exact.py` | `cdbab37a109f30f0507bf2f5a348ca92786ebb81661e707b69eb85936a7ed3c9` |
| `algorithms/su3_j34_20261118/third_action_rules/q2d_sp_exact.py` | `f2a4e7f8b3cdc7c3df6c95b6379007d015ae7d5c040d02d7271d1335460b4386` |

The Q1 Taylor weights remain
`2 binom(m,k) binom(n,l)/((m+n+2)(k+l+1))`, with their original input and
output factorials. The Sp completeness factors remain 1/2. The Q2
interval/triangle moment has zero-jet value 1/24, and the upstream
coefficient remains `-1/6`; both Sp colour contractions retain their
original 1/2 factors. The imported theta rules and native dependencies are
included in execution snapshots. No archived sector answer is read.

The imported `q2bmn.py` supplies only `triple_rule` and the reordering sign;
its runtime SHA256 is
`c7cf501e540c80ac89913e60a0832d179e397901ab5e19bfac51303859ed8c69`.
Jet dependence is supplied by the exact moments in `q2d_sp_exact.py`.
On excess-three inputs the selected three letters must saturate all six
available slots with odd flavours, so those selected inputs have zero
jets. The stronger jet-complete implementation is nevertheless exercised
by the generic excess-four controls.

These trace operations are polynomial differential operators in the
independent adjoint matrix coordinates, with the finite Sp completeness
relation used to reconnect traces. If a trace polynomial is the zero
polynomial on those coordinates, every coordinate derivative is zero.
Hence every Qr preserves the ideal of finite-colour identities. This is
why applying the native differential to an arbitrary finite representative
and then using the complete target projection is well-defined. The direct
matrix checker additionally applies every required positive kernel to
every supplied source relation. The Q0 identity condition is checked in
every generated full map.

The operators use flavour and dotted epsilon tensors and commute with the
compact bosonic raising operations. Therefore the simultaneous highest
weight spaces are preserved. This does not establish a quantum Ward
identity for an odd substitution such as theta times a dotted derivative.
No such transport is used by this engine.

## Complete correction families

Every classical node contains the complete finite cochain spaces at three
adjacent lengths, every finite identity, both Q0 maps, the full kernel,
all cohomology representatives and separating duals. Formal cohomology
is not assumed to vanish. All rational coordinates and Q0 primitives are
explicit.

For each parameter column, the order-n equation is exactly

\[
Q_0O_n+Q_1O_{n-1}+Q_2O_{n-2}+\cdots+Q_nO_0=0.
\]

The algorithm computes the whole residual vector, pairs it against every
classical dual and takes the exact kernel of the entire resulting
obstruction matrix. This kernel transforms every previous correction
column simultaneously. The remaining residual is expressed in the full
incoming Q0 image and yields an explicit negative primitive for `O_n`.
Every class of the new correction space is then appended as an independent
homogeneous parameter, with zero leading component. At the next order
these parameters are included in the same full obstruction matrix.

No individual correction is frozen before later solvability is known.
In particular, a leading class can survive because an earlier homogeneous
correction cancels a later obstruction; this possibility remains in the
linear family.

Exact homogeneous corrections are also accounted for. If an arbitrary
solution contains the additional term `Q0 B` in `O_k`, subtract the exact
quantum boundary

\[
Q(\hbar^kB)=\hbar^kQ_0B+
\hbar^{k+1}Q_1B+\hbar^{k+2}Q_2B+\cdots .
\]

This changes no earlier coefficient, removes precisely the unwanted exact
term at order k and changes each later coefficient by its displayed
native `Qr B`. Nilpotence guarantees that every lift equation is
preserved. Each displayed term has exactly the required correction
weight and length. Repeat in increasing k. The charge endpoint makes the
procedure finite. Thus quotienting homogeneous freedom by Q0 boundaries
has an explicit triangular reconstruction and discards no solvable lift
or obstruction. This is a gauge change by an exact quantum boundary, not
a projection onto a selected physical subspace.

`all_outgoing` executes every charge-allowed order. It returns the image of
the complete final parameter family on the initial classical cohomology.
All later coefficients vanish by negative flavour charge, so this image
is exactly the all-order leading survivor space.

## Every incoming source

For each allowed order r, `all_incoming` constructs the complete classical
cohomology at the incoming profile above and solves orders 1 through r-1,
including every homogeneous correction. Its order-r residual is paired
against every target dual. The union over all r is the entire incoming
leading image; no source type is declared absent because it resembles a
graviton or a descendant.

Completeness follows in both directions. A source with its first nonzero
quantum image at order r satisfies the preceding r-1 equations and hence
occurs in that complete family, up to the explicit exact gauge changes
above. Conversely, the full quantum image of any such truncated source
is a closed quantum boundary. Subtracting its order-r Q0 primitive makes
its leading coefficient the reported target cohomology representative;
all higher coefficients come from the same native Q action. Therefore
every reported incoming class lies in the outgoing survivor space.

The final result is the quotient of the complete leading survivor space
by this complete incoming image. It is the associated-leading
perturbative spectral-sequence decision. It does not identify a formal
power-series torsion module with physical cohomology.

## Direct check and current controls

`quantum_verify.py` does not import the correction-family implementation.
It constructs every column of both full quantum matrices on the finite
strip, verifies their product is zero and computes exact rational kernels.
The cycle matrix is restricted to cochains whose earlier strip components
vanish. Incoming boundaries are selected by the exact kernel of their
entire earlier-component matrix. Both leading images are then compared
as rational subspaces with the recursive result. Native polynomial
kernels and native basis construction are explicitly shared inputs.

The predeclared control is only Sp3, using two slices of the same known
protected low-charge strip. Fixed trace templates and first jet dressings
exercise nonzero Q1 and Q2 actions and every coefficient of Q squared
through order four. Complete matrix checks exercise explicit correction
primitives, all homogeneous first corrections and a second order. These
are preparation controls and earn no discovery points.

`quantum_block_verify.py` is the complete large-block verifier. It avoids
the dense unreduced quantum matrix while retaining the entire problem:
each independently certified Q0 cochain space is split by its full kernel,
image, representatives and duals; every residual is recomputed natively;
every proposed exact primitive is checked; every small obstruction kernel
has both exact annihilation and a complete-rank minor; and every new
homogeneous classical class is explicitly appended. Thus at each order
the parameter count is exactly the previous parameter count minus the
obstruction rank plus the full correction cohomology dimension. The
triangular full-Q boundary argument above accounts for the exact part of
every homogeneous solution. These local exact eliminations prove the
same full-strip solution space, not a sampled or restricted subcomplex.
The two known Sp3 slices compare this certificate checker with the direct
whole-strip matrices. Positive kernels and the all-loop nilpotence theorem
are shared mathematical inputs; the literal Q0, rank/kernel/dual acceptance
and reconstruction of every coupled equation are independent checks.

`quantum_candidate.py` fixes the actual literal candidate as its leading
cochain. Its first outgoing failure has a nonzero separating functional on
the full residual quotient, including all lower incoming images. Its first
incoming failure includes a full polynomial quantum-boundary witness. A
survivor has a literal completion and a functional annihilating the complete
incoming image. Reporting a block dimension alone never certifies that
candidate. An additional Q0-exact term is retained in its literal completion;
no representative normalization is silently changed.

```sh
python3 algorithms/sp_general_trial_20261204/quantum_controls.py \
  --work /absolute/fresh/control-directory
```

Every required order outside the implemented Q0/Q1/Q2 range raises an
error unless the stated universal bound proves it zero. Missing spaces or
unhandled vacuum endpoints likewise raise. They never become a zero rank
or an all-order survival claim.

## Protected products and descendants: permitted and missing steps

The all-loop manuscript at immutable commit
[`dcab65c7d758aef018b61e0b71ce398dca20c4d4`](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex),
section `sec-graviton-closure`, theorem `b-00630`, proves that fixed
bracketings of quantum products of single-graviton representatives are
Q closed and have ordinary products as their leading terms. A single
graviton is a component of `Tr(dC)^p`. Each contracted `dC` supplies at
most one odd derivative, while an order-n kernel requires 3n odd
differences on n+1 inputs; `3n-(n+1)=2n-1>0`. The positive action on a
single graviton vanishes. Quantum Leibniz then gives closed finite
completions of products. The ordinary product alone is not asserted to
be annihilated by Q, and closure alone does not prove nonexactness.

This theorem can remove incoming higher-page obstructions only after an
exact, complete certificate that the entire incoming cohomology is spanned
by those product classes. The known Sp3 product ranks are not assumed at
a different rank or weight. Such a certificate must enumerate all factor
components before taking the final highest-weight kernel: multiplying
only highest-weight factor representatives omits legitimate tensor-product
components.

Similarly, the full formal-cohomology image contains every product or
descendant built wholly from formal classes. It does not automatically
contain products with a finite-rank fortuitous factor. Those factors and
all their relevant components must be computed or excluded by proof.
The separate primitive/descendant engine handles this classical question;
this quantum engine does not infer its answer from formal fortuity.

The published classical odd substitutions are not used to carry an
all-order incoming exclusion between distinct charge sectors. Such a
shortcut would require a filtered quantum Ward identity, including its
correction and gauge-defect terms. That identity is presently not an
assumption of any certificate here.
