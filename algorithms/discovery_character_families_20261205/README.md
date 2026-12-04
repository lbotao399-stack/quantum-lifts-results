# Generic full-jet prefilter for SU, Sp and odd SO

**Result:** the prospectively registered three-family window contains
**1,172** complete highest-weight/length blocks. Exact character bounds
exclude **1,038** from classical fortuity, including **489 nonempty native
source spaces**. The remaining **134** are retained for differential
calculation. This is a lossless discovery prefilter, not a new positive
class or a completed generic cohomology solver.

[Family proof](PROOF.md) · [Prospective registration](REGISTER.json) ·
[Full output](screen.json) · [Independent replay](independent_check.json) ·
[Resource receipt](RUN.json).

## Input and complete domain

The interface accepts a group family, its existing parameter and any
nonnegative dominant native five-weight tuple in dotted-first order.
It retains every divided-Taylor letter and every derivative distribution.
It handles the complete weight space; SU charge-conjugation components
are not discarded or silently fixed.

| Family | Parameter | Implemented domain |
|---|---|---|
| SU | defining dimension N | N at least 3 |
| Sp | rank N, defining dimension 2N | N at least 3 |
| SO | defining dimension N | odd N at least 5 |

Even SO is explicitly rejected because its epsilon/Pfaffian invariant
sector needs an additional construction. The new interface cannot start
an SU(2), Sp(1) or SO(3) scan.

The fixed registration was published at
`24351f8ccfc456abbf631702e9d260a517caed65` before computation. It includes
SU(3), SU(4), Sp(3), Sp(4), SO(5) and SO(7), dotted weights `(0,0)`,
`(1,1)`, `(2,2)`, and every dominant flavour triple with total from zero
through four. Every admissible length and its outgoing endpoint are
included. Three additional complete weight columns contain the already
known SU(3), Sp(3) and Sp(4) positive controls. There are **201** complete
weight columns, including the vacuum and derivative-free sectors.

| Family | Complete columns | Discovery blocks | Exactly excluded | Excluded with nonempty source | Unresolved |
|---|---:|---:|---:|---:|---:|
| SU | 67 | 390 | 292 | 123 | 98 |
| Sp | 68 | 404 | 393 | 197 | 11 |
| Odd SO | 66 | 378 | 353 | 169 | 25 |
| **Total** | **201** | **1,172** | **1,038** | **489** | **134** |

The other 549 exclusions have an empty finite source. The declared box is
a complete charge-window calculation, not a complete physical level
census. All unresolved sectors remain visible in the output.

## What is computed

The exact species cycle-index calculation uses:

```text
SU adjoint = End(V) - trivial,
Sp adjoint = Sym^2(V),
SO adjoint = Lambda^2(V).
```

In the SU calculation, each permutation cycle contributes
`p_k p_-k - 1`. Inclusion-exclusion has a minus sign for each removed
**cycle**, not for each removed tensor position. The proof derives this
contraction and the complete finite-rank character formula explicitly.

For odd SO, `-identity` reverses orientation but acts trivially on the
even defining tensor degree `2Y`. SO and O therefore have the same
invariants in every adjoint tensor power. There is no missing epsilon
sector. This statement fails in even dimension, which explains the
explicit input rejection there.

The complete highest-weight stable and finite characters give the
dimension of every finite-rank identity space. Trace generation is
surjective in each admitted family. The connecting map then proves

```text
H^Y(C_finite) / image[H^Y(C_stable)] -> H^(Y+1)(I_finite),

0 <= dim(fortuitous quotient at Y)
  <= min(dim(C_finite at Y), dim(I_finite at Y+1)).
```

The upper endpoint zero is a proof of no fortuity. A nonzero endpoint
remains an interval; the program never calls it a cocycle. Stable
acyclicity is not assumed, and ordinary cohomology is not asserted to
vanish.

No archived representative, rank, relation, evaluation frame, kernel or
dual enters construction. The generic content engine is the unchanged
source from the preceding Sp packet. The three family gauge-character
engines are generated from representation identities, without a list of
allowed target tuples.

## Known positive controls are retained

| Control | Source length | Retained fortuitous interval |
|---|---:|---|
| SU(3), `(4,4,3,0,0)` | 7 | `[0,3758]` |
| Sp(3), `(3,3,5,0,0)` | 9 | `[0,174]` |
| Sp(4), `(3,3,7,0,0)` | 11 | `[0,183]` |

The SU(3) row is the full highest-weight space, with 3,758 finite source
directions. It contains both charge-conjugation components; the known
one-dimensional primitive fortuitous quotient in a selected component
is a retention control, not an input or a new result here.

## Independent complete replay

The constructor uses beta-number symmetric characters and incremental
cycle polynomials. The checker enumerates actual connected rim strips,
explicit subsets of permutation cycles, rational species projectors and
ordered native letter contents. For SU stable ranks it also performs the
full character sum instead of using the constructor's character-
orthogonality shortcut.

The complete verification reconstructs **2,746 finite/stable dimension
maps**, checks **all 1,172 bounds**, and passes **132 scalar/exterior
controls**, **918 rim-strip controls**, and **two sign-sensitive SU cycle
controls**. All 201 registered columns and every required length are
checked. Both processes exit with code zero.

Shared mathematical assumptions are stated in `PROOF.md`: the native
alphabet, standard classical-group invariant theory, Schur branching and
the even-group Weyl formula. The checker does not import the new production
character or screen implementation. Its content and rim-strip code comes
from the already public independent Sp checker, with exact source hashes
in the receipt. Thus the code is independent at the decisive character
and content steps; the representation-theoretic inputs are shared.

| Observed stage | Wall time (ns) | Processor time (ns) | Peak RSS (KiB) |
|---|---:|---:|---:|
| Complete construction | 9,380,576,889 | 9,344,555,810 | 80,560 |
| Independent complete replay | 6,070,493,962 | 6,053,698,908 | 69,160 |
| **Sum of stage durations** | **15,451,070,851** | **15,398,254,718** | — |

These measurements cover the screen and its independent reconstruction.
Their sum is not an enclosing orchestration timer, performance median,
complete discovery speedup or Pro-budget new-discovery certificate.

## Reproduce or screen a new complete weight

From the repository root:

```sh
python -B algorithms/discovery_character_families_20261205/screen.py --registered-window --out algorithms/discovery_character_families_20261205/screen.json
python -B algorithms/discovery_character_families_20261205/independent_check.py --out algorithms/discovery_character_families_20261205/independent_check.json
```

The generic interface also accepts other admitted group/charge inputs:

```sh
python -B algorithms/discovery_character_families_20261205/screen.py --family SU --parameter 4 --weight 2 2 2 1 1 --out /tmp/su4_full_weight_screen.json
python -B algorithms/discovery_character_families_20261205/screen.py --family SO --parameter 7 --weight 2 2 2 1 1 --out /tmp/so7_full_weight_screen.json
```

These calls return every length of the requested native highest-weight
complex. They do not select a hidden small subsector. All arithmetic is
exact and uses the Python standard library plus the pinned repository
source modules.

Reruns produce new observed timing fields and output hashes. The independent
checker verifies its supplied report; `RUN.json` preserves the original
published execution. No scoring ledger is modified. In particular, the
already earned three-family solver gate receives no duplicate point.
