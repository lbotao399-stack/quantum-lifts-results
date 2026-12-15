# Generic Sp classical construction

**Research preparation; zero new score.** The only full nontrivial control
executed for this implementation is the already accepted native Sp3 block
`weight=(3,3,5,0,0), length=9`. No new Sp4 target has been evaluated.

## Input and API

```python
from classical import build_complex, run_complete

result = run_complete(rank, weight, length, empty_workdir,
                      space_factory=NativeSpace)
```

The weight order is `(z_plus,z_minus,theta1,theta2,theta3)`. Each matrix is
stored as a list of sparse columns: target coordinates are rows and source
coordinates are columns. Coefficients are exact rational numbers in the
existing native Taylor convention. `NativeSpace` retains the simultaneous
dotted and flavour highest-weight block. A `full_weight_space=True`
factory retains the full raw weight space instead; its character calculation
must omit Weyl highest-weight differences.

The public CLI intentionally exposes only the accepted control during this
preparation:

```sh
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -B algorithms/sp_general_trial_20261204/classical.py \
  --control accepted-sp3 --workdir /tmp/empty-sp3-general-control
```

## Complete spaces and finite identities

All positive-degree Taylor letters and every complete multitrace content at
the declared weight and length are generated. The bound on a single
letter's total Taylor degree is `sum(weight)-length+1`, forced by positivity
of the other letters. There is no selected derivative window.

For highest weights, every native raising equation is solved exactly in
every trace-shape block. A full weight factory omits that projection and
keeps every canonical multitrace. Neither option supplies a candidate.

The space is split only by actual fermion degree and the complete multiset
of `(dotted Taylor order, number of theta indices)` of its letters. These
are exact homogeneous components. Every component, including a component
of zero finite dimension, is retained. Independent rescaling of each full
letter type makes the component coefficient projections legitimate native
linear functionals.

The exact symplectic character gives a finite-dimensional upper bound. A
native integer evaluation frame produces a nonzero minor of that complete
dimension. The minor proves that the frame is injective over the rationals.
Every non-pivot formal vector is then expressed in the selected finite
basis. The coefficients are reconstructed over the rationals and checked
on the complete injective frame.

For each integral relation, a uniform absolute evaluation bound is

```
sum of absolute coefficients * (maximum fermion degree)! * (4*rank)^length.
```

Independent prime evaluations whose product exceeds twice this bound
certify exact integer zero, rather than a probabilistic zero. The identity
coefficient matrix has an identity submatrix on every omitted formal basis
index. Thus the displayed relation vectors are independent, and their
number equals formal dimension minus the exact finite dimension. They are
the entire relation space.

All three adjacent spaces are constructed this way. In particular, the
engine does not omit predecessor identities or target identities merely
because a smaller quotient certificate would suffice for a special case.

## General cohomology, without assuming formal acyclicity

Every formal predecessor and centre vector is acted on by native `Q0`.
Its full polynomial image is expressed exactly in the next complete formal
basis, retaining mixed fermion degrees. The finite differential is obtained
by the exact formal-to-finite projection. Every source identity is checked
to map to zero in the finite target, and the full diagram commutes.

The solver computes independently:

1. The complete formal kernel, incoming image, cohomology representatives
   and duals.
2. The complete finite kernel, incoming image, cohomology representatives
   and duals.
3. The image of **every** formal cohomology representative in finite
   cohomology, and the quotient by that entire image.

The formal cohomology is allowed to be nonzero. The previous fixed Sp3
acyclicity reduction is not assumed by this implementation. All classical
cycles are exported so that a later quantum calculation can retain its
complete homogeneous correction freedom.

Kernel vectors have an identity submatrix on their free coordinates and
are checked against every outgoing column. The incoming rank is exact over
the rationals. Each cohomology dual annihilates every incoming column and
pairs as the identity with every reported representative. Fortuitous duals
also annihilate the complete image of formal cohomology.

## Independent verification

`classical_verify.py` independently writes out the literal Taylor `Q0`
operation, symplectic reversal and highest-weight raising checks through
the previously audited literal verifier. It reconstructs all native
frames, checks their full character-sized minors, and rechecks every
rational identity by the bounded-integer CRT argument.

The cohomology verifier does not replay the producer's rational RREF as its
acceptance criterion. Modular rank lower bounds, explicit complete kernel
vectors, exact nilpotence, and all rational primal/dual pairings give
matching upper and lower dimensions. It checks the complete maps on every
formal input and their descent to every finite input.

Character arithmetic, complete formal enumeration and the native C++ trace
backend remain shared dependencies. Separate dense NumPy controls check
native evaluation entries. The independent literal differential and the
rank/kernel/dual proof are decisive checks within that stated dependency
boundary.

## Accepted Sp3 development control

The complete v1 control is preserved in
[`controls/accepted_sp3_v1/manifest.json`](controls/accepted_sp3_v1/manifest.json).
Its archive contains every output and the exact 21-file source snapshot
used by the run. The later optional full-weight factory hooks are a
separate interface change; the v1 receipt authenticates its archived source
snapshot, not an unexecuted new target.

| Native length | Complete formal dimension | Complete finite dimension | Complete identity dimension |
|---:|---:|---:|---:|
| 8 | 2624 | 2559 | 65 |
| 9 | 2870 | 2689 | 181 |
| 10 | 1455 | 1281 | 174 |

```text
Formal incoming rank = 1672
Formal outgoing rank = 1198
Formal H dimension = 2870 - 1672 - 1198 = 0

Finite incoming rank = 1607
Finite outgoing rank = 1081
Finite H dimension = 2689 - 1607 - 1081 = 1
Image of full formal H = 0
Fortuitous quotient dimension = 1
```

The independent verifier checked all 420 identities, 51,012 canonical and
raising word occurrences, 5,494 literal differential/nilpotence inputs,
16,296,101 logical native frame coordinates and 2,850,708 bounded-CRT zero
coordinates. All homogeneous classical cycles and every exported dual were
checked.

Construction including serialization took **393.835109070 seconds wall**
and **382.210312760 seconds process CPU**. The separate complete verifier
took **202.456567276 seconds wall**. These are development correctness
measurements; no fastest-original comparison or performance milestone is
claimed.

The unrestricted finite rational cohomology stage took
`359.991221250 - 173.435243883 = 186.555977367` process CPU seconds between
the recorded checkpoints. This identifies a concrete future optimization
target: a general identity-complex exact-sequence calculation can avoid a
large finite rational RREF while retaining nonzero formal cohomology and
all native cycles. That optimization has not been implemented or claimed
by this control.

## Explicit limits

The output is complete classical cohomology and its quotient by the full
formal image. It is not yet the quotient by all proper products,
descendants and previously accepted finite-rank families. Products must
include lower-weight components of each factor representation, not merely
products of factor highest weights.

No positive quantum differential, all-order survival, physical energy
statement, new primitive seed, or Pro-budget discovery follows from this
control. Those require their separate complete native calculations and
prospective protocols. The analytic first-identity window in
[`SFT_WINDOW.md`](SFT_WINDOW.md) records a possible reduction and its
remaining gaps without making those claims.
