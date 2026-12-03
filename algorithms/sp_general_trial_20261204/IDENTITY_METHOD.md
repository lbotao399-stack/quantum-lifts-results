# Complete cohomology from the finite-identity sequence

This is an optional exact-algebra implementation in
`identity_cohomology.py`. The direct complete solver remains available.
No formal acyclicity, known candidate, fixed cohomology dimension, or omitted
identity direction is assumed.

## Exact calculation

The input consists of all three complete formal and finite spaces, the two
complete differentials, the entire centre and target identity bases, and
the complete formal cohomology. All inputs are freshly constructed by the
generic engine in a complete run.

First construct an exact basis of the formal outgoing image with explicit
preimages. Reducing every target identity against this basis produces a
linear map from the **entire** target identity space to the formal
cokernel. The kernel of that map is exactly

```
(all target identities) intersection image(formal Q0).
```

The full outgoing image of all centre identities lies in this intersection.
Its quotient is the complete fortuitous quotient. This follows directly:
every finite closed centre vector has a formal lift whose differential is
a target identity; changing that lift by a centre identity changes its
defect by the differential of that identity. A zero defect is precisely a
formal closed lift. A target identity in the formal image has an explicit
preimage, so every class in the intersection quotient is attained.

No identity space at the next-next length is required. Being in the formal
image already supplies the required formal closure by exact nilpotence.

## Keeping nonzero formal cohomology

Closed centre identities can remove formal cohomology classes. The solver
takes the full kernel of the differential on centre identities, maps every
such closed identity into the complete formal cohomology using its exact
duals, and quotients that whole image.

The resulting surviving formal classes, together with preimages of the
new target-identity classes, give the complete finite cohomology. This is
valid whether formal cohomology vanishes or not.

In particular, a nonclosed centre identity is never treated as a formal
cohomology class. That distinction is necessary both for dimensions and for
well-defined finite duals.

## Native separating duals

The target identity basis is normalized on its omitted formal coordinates:
those coordinates form an identity matrix. Therefore a functional on its
identity coefficients extends explicitly to the corresponding coordinates
of the full formal target.

For each new class, compose this extended target functional with the full
formal `Q0`. It annihilates every formal closed vector, every boundary, and
every centre identity. Its values on the selected finite basis define the
required native dual.

For each surviving formal class, begin with its formal cohomology dual.
It already vanishes on closed centre identities, but need not vanish on
nonclosed centre identities. Solve exactly for a target functional whose
value on every identity image equals this discrepancy; subtract its
composition with `Q0`. The discrepancy is compatible because it vanishes
on the complete kernel of the identity differential. Finally subtract the
new-class duals as needed to obtain the full identity pairing matrix.

The implementation checks every dual on **all** native incoming columns,
all centre identities before descent, all surviving formal classes, and
all new finite representatives. No dual or coordinate support is supplied
as input.

## Every homogeneous cycle

The identity calculation gives the exact outgoing rank and finite
cohomology dimension. A complete-rank modular minor selects actual native
incoming columns as a boundary basis. The concatenation

```
independent native incoming columns + every finite H representative
```

is the whole native kernel. The incoming minor proves boundary
independence; the exact dual pairing proves the extra classes independent
modulo boundaries; the outgoing minor gives the matching kernel upper
bound. Each column is checked to be closed.

The certificate therefore exports every homogeneous cycle without forming
a large rational RREF of the finite differential. The selected boundary
source indices also provide a smaller exact preimage solver for later
quantum correction equations.

The independent verifier accepts this basis using the same matching upper
and lower bounds. It does not assume that an explicit complete kernel must
use an RREF free-coordinate identity matrix.

## Interfaces

```python
from identity_cohomology import cohomology_from_spaces

result = cohomology_from_spaces(
    predecessor, centre, following,
    formal_maps=[formal_incoming, formal_outgoing],
    finite_maps=[finite_incoming, finite_outgoing],
    formal_h=complete_formal_cohomology,
)
```

All optional arguments can be constructed from the supplied complete spaces.
The result includes formal cohomology, finite cohomology, fortuity, and both
maps. Finite cohomology contains `boundary_source_indices`,
`boundary_basis`, the complete `kernel`, every representative and every
dual. The native bases and matrix convention are unchanged.

The complete engine enables it with `cohomology_method="identity"`, or:

```sh
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -B algorithms/sp_general_trial_20261204/classical.py \
  --control accepted-sp3 --cohomology-method identity \
  --workdir /tmp/empty-sp3-identity-control
```

## Component controls and limits

Sixteen exact synthetic complexes passed. They retain nonzero formal
cohomology, include closed identities which kill formal classes, include
nonclosed identities which require correcting the dual, and include target
identities outside the formal image. Twelve controls apply independent
unimodular changes of all ambient coordinates, so the checks do not depend
on a coordinate-aligned decomposition. No native rank or charge sector is
computed by these synthetic controls.

The component replay uses only the complete spaces/maps generated by the
accepted Sp3 direct control, then compares its independently generated
result with that control. It finds finite incoming rank `1607`, outgoing
rank `1081`, finite cohomology dimension `1`, formal-image dimension `0`
and fortuitous dimension `1`. The old complete dual pairs the newly
generated representative to `-18`, certifying agreement of the nonzero
class without imposing a normalization on the new representative.

The replay took **32.612003259 process CPU seconds** and
**32.619711722 wall seconds**. Its complete exact output and three-file
source snapshot are in
[`controls/identity_component_v1/summary.json`](controls/identity_component_v1/summary.json).
This is a component replay, not a fresh candidate-free native construction,
not an end-to-end performance comparison, and not a scientific milestone.
The integrated implementation subsequently passed a fresh complete entry
run and its independent native verification. Its source snapshot and full
packet are in `controls/accepted_sp3_identity_v1/`. The constructor took
230.526146553 wall seconds and 219.090363643 process CPU seconds; the
independent checker took 168.796871100 wall seconds. Every finite identity,
native frame coordinate, differential column, homogeneous cycle and dual
was retained. This is an accepted-sector correctness control, with no
performance or new-physics score claim.

This implementation still constructs all explicit formal and finite
cochains. It does not yet implement the proposed compact unbounded-rank
SFT algorithm in `SFT_WINDOW.md` and establishes no polynomial complexity
bound for that separate proposal.
