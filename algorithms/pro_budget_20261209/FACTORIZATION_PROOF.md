# Complete block elimination of the native equations

The full raw source and every raising equation are the same as in
`full_native_primitive.py`. The invariant `native.shape` records every
trace's jet order and flavour count at every slot, with the original
cyclic and reversal identifications. All three raising operations preserve
that shape. Distinct source shapes therefore have disjoint raising-output
coordinates. Solving each complete block gives the complete raising kernel;
every block and every homogeneous direction are retained.

`factored_native_primitive.py` checks every returned kernel vector against
every original raising equation, checks independence, and compares the
total dimension with the complete stable highest-weight character. At a
non-dominant weight, a simultaneous highest vector is absent in the finite
polynomial representation; the exact full equations must give dimension
zero as well. This does not remove any non-dominant raw source from the
calculation.

The full native differential is then applied to every vector of this
complete kernel basis. Its exact equation has the original literal target
and retains its entire homogeneous kernel. Each particular and homogeneous
solution is expanded back into the unchanged full native trace source.
The original differential and all three raising equations are checked
again. The complete joint rank equals the full raising rank plus the
differential rank on its complete kernel. Consequently the complete joint
rank plus the retained homogeneous dimension equals the raw source count.

This is exact elimination of a linear constraint. It constructs no
idempotent, discards no trace-count coordinates and applies no compact
highest projector. It does not identify a chosen vector with its image
under a representation projection.

If the restricted differential equation is inconsistent, the literal joint
reference constructs an exact separating functional on all original
output coordinates. If that fallback reaches a declared resource guard,
the outcome is unknown. A partial dual is never promoted to a full joint
separating certificate.

The prospective comparison uses the same twelve historical native examples
as the already published complete literal reference. Independent FLINT
ranks check both complete joint kernels. For each consistent example,
the difference between the two particular solutions is checked against
the full joint equations. All homogeneous vectors are retained and their
joint span has the same complete dimension. No new gauge-rank or unknown
discovery sector is selected by this comparison.
