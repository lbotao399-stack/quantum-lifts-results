# Complete native ghost-deletion map

The map from every allowed four-ghost tensor to every three-ghost/four-ghost
output is now computed over the rationals. The calculation retains all
adjoint-coupling types and solves their coefficients simultaneously. It
constructs no state-selection operator and discards no complementary
representation.

| Exact result | Value |
|---|---:|
| Original scalar labels, including zero ghost spaces | 190 |
| Nonzero source labels | 97 |
| Independent source ghost columns | 182 |
| Complete output highest columns | 770 |
| All simultaneous intertwiner coordinates | 12514 |
| Largest simultaneous square | 524 |
| Literal rational coefficient equations | 1434467 |
| Residual | 0 |

The source columns are the previously verified full pure-ghost and dotted-spin
kernels. Pairing them with every scalar multiplicity still gives 30112
parameters. **This map alone does not decide the third differential or earn
any score point.** The complete matter and differentiated-scalar equations
remain required.

## Native equations and completeness

The notation and native metric are those of the
[existing tensor conventions](../../f4_seventh_extension_20261212/TENSORS.md).
Only their literal highest-weight presentation and Casimir identities are
used here. The former component-extraction implementation is not called.

The first output factor is the complete three-ghost bracket kernel
`(0,0,2,0)`; the second is the complete four-ghost bracket kernel
`(0,0,2,1)`. For each output highest weight, the entire seed space is the
native exterior-four weight space obtained by subtracting `(0,0,2,0)`.
Every seed satisfies the full two-slot bracket contraction and the four
simple raising powers `(1,1,3,1)`. The lowest-weight presentation proves
that these equations determine the complete highest tensor. Thirty-two
prime-field kernels give matching upper dimensions, and 770 independent
rational columns satisfy every literal equation and identity pivot minor.
Thus these are exact complete output bases.

For each of the 97 source labels, `prepare.py` enumerates every dominant
weight in its tensor product with the adjoint. The adjoint seed equations
use all four powers given by the source label plus one. They give 1897
nonzero coupling types and 2029 coupling copies. An output type absent
from the full output kernel has zero dimension; its absence is determined
by these complete native equations.

The original 52 arrays are reconstructed directly from the source seed
using the native recurrence with four-ghost Casimir 72. The independent
source verification already established this recurrence on the complete
three-ghost lowest line `(11,12,42)`, with colour 18 giving the original
four-ghost lowest line with positive sign.

For every allowed coupling, `simultaneous.cpp` constructs its entire
intertwiner column by the opposite Casimir recurrence. Its highest
coefficient is the native contravariant pairing of the adjoint input with
the declared adjoint seed. All these columns enter one simultaneous
coordinate matrix. Complete independent adjoint evaluations and every
output pivot coordinate give a square matrix. Each of the sixteen runs
checks a nonzero determinant and every equation in that square. No
part of the original tensor is extracted or subtracted during this solve.

Finally `exact.cpp` reconstructs the original arrays afresh, reconstructs
all output arrays from the proposed rational coordinates, and compares
every native coefficient for all 52 colours. The resulting equality is
an equality in the full native tensor space: contraction on the
irreducible first three-ghost factor is injective on highest tensors by
its complete lowest-weight presentation.

## Normalization for later contractions

`coordinate-layout.json` retains the literal adjoint seed vectors. A seed
has weight equal to the output label minus the source label. Its highest
evaluation coefficient at colour `a` is `B(e_a, theta(seed))`, with the
native involution already fixed in the preceding packet. Each coordinate
row is ordered first by coupling type, then by its adjoint multiplicity,
then by the output highest column. All multiplicities are retained.

These coefficients are dual to the complete coupled singular-vector
basis, not coefficients obtained by assuming diagonal multiplicity Gram
matrices. In a scalar/ghost invariant contraction they pair with the
scalar image of each corresponding full coupled singular vector.

## Exact evidence and reproduction

Sixteen complete modular map runs reconstructed every rational map
coefficient. Maximum numerator and denominator sizes are both 82 bits.
The GMP replay used 92.595854 user seconds and 0.288424 system seconds,
with peak resident memory 78300 KiB on one processor. Its last line is

```text
PASSED 97 182 1434467
```

The rational map file has SHA-256
`8bc34db9c716f59a3b9960e5a56ce9a4c813fceb4249be431259e8de3ccf3546`.
The [receipt](receipt.json) pins every source and archive. The 49 archives
preserve 7710 individual inputs, finite-field kernels, map files, logs and
resource records, with total compressed size 28410915 bytes.

From the repository root:

```sh
python3 -B algorithms/physical_to80_20261213/ghost_deletion/replay.py --work /tmp/f4-ghost-deletion-replay
```

This authenticates and restores every archived file, reconstructs and
checks the complete output basis, reconstructs the map coefficients,
compiles the GMP checker, and checks the full literal map. Python 3,
SymPy, a C++17 compiler and GMP are required. Assertions must remain on.

The initial eight-prime output-basis reconstruction was insufficient and
is retained as `target-eight-prime-failure.json`; the complete thirty-two
prime reconstruction resolves it. An unavailable `/usr/bin/time` wrapper
failed before execution; the successful resource record uses operating
system child counters. Neither failed attempt supplied an exact claim.

## Next full system

The next scalar space is the complete kernel of the adjacent transfer in
the full `(2,2,2)` scalar space tensored with the exterior cube. Its 53
first-factor types and 202 copies must all be retained before imposing
the transfer. The resulting `(3,3,3)` space has all 190 labels and 16151
copies. Native bracket and marked rows must then be imposed on the full
30112-dimensional paired domain.

For a sufficient full-family third-order zero proof, retain the five
columns of the old dual kernel together with the 30112 new parameters.
Impose all inhomogeneous matter equations and all differentiated-scalar
equations simultaneously. If its attainable old scalar values span the
old three-dimensional scalar image, the actual old functional admits an
extension while retaining its two homogeneous freedoms. Failure of that
surjectivity alone would not decide the particular seventh-power class.
Both source compatibility conditions remain part of any obstruction or
positive-map claim.
