# Complete incoming-channel reconstruction for the Sp(4) parent

The published parent has flavour-first weight `(7,2,2;1,1)` and length11.
The native charge rule permits only one positive incoming page: its source
is `(8,3,3;0,0)` at length11. This packet reconstructs that entire classical
source channel. It does not infer the parent's outgoing quantum closure.

## Completed universal calculation

| Length | Universal cochains | Finite Sp(4) dimension | Finite identity deficit |
|---:|---:|---:|---:|
| 10 | 5039 | 5023 | 16 |
| 11 | 9521 | 9389 | 132 |
| 12 | 9466 | 9155 | 311 |

The two complete universal maps have nonzero minors of orders3767 and5754,
with determinants192664 and513070 modulo1000003. Independent literal
differentiation verifies every source cochain, every raising equation and
every squared differential. Consequently, over the rationals,

```text
9521 - 3767 - 5754 = 0.
```

This is the universal incoming source cohomology. The finite Sp(4) conclusion
still requires the finite identity complex. It cannot be inferred by replacing
the middle dimension9521 with9389 while keeping universal map ranks.

The independent character script enumerates all seven undifferentiated native
species from their occupations and applies the GL3 Weyl alternation. Its colour
characters use literal rim-strip deletions, independently of the production
character algorithm. It reproduces all three finite dimensions above.

## Complete finite-colour obligation

The ongoing calculation generates literal polarized symplectic Pfaffian
identities, applies the full flavour highest projector, and certifies their
independence in actual trace coordinates. If the complete length12 identity
space is acyclic, the long exact sequence of the universal complex, its finite
identity subcomplex and the finite quotient proves that the finite length11
incoming source is acyclic. The universal calculation alone earns no point.

Every fermion-degree component of each differential is retained together.
Adding ranks of separately projected image components would be invalid.
No finite-field kernel is treated as a rational identity, and no classical
odd transport is treated as an all-order quantum symmetry.

## Reproduce the completed calculation

Use Python3 with NumPy, SciPy, python-flint0.9.0 and the repository's pinned
native runtime. Start with an empty `WORK` directory. The source builder writes
atomic, hash-checked checkpoints; an interrupted unfinished length is rebuilt.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/sp4_incoming_20261204/run.py --length 10 --work WORK
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/sp4_incoming_20261204/run.py --length 11 --work WORK
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/primitive_search_continuation_20261204/formal_ranks.py --lengths 10 11 --work WORK
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/primitive_search_continuation_20261204/verify_formal.py --lengths 10 11 --work WORK --output WORK/independent-formal.json
python -B algorithms/sp4_incoming_20261204/verify_characters.py WORK/independent-characters.json
```

The public compact receipts retain all selected row/column identifiers,
determinants, input/code hashes, exact dimensions and execution resources.
The deterministic native builder reconstructs every coefficient of their
complete source files; the source files are not supplied as scientific input.
The independent universal check covers14560 complete differential columns.

Current status: complete universal source and independent finite character
dimensions; finite-colour identity calculation in progress. No incoming-map,
full survival, new primitive-family or scoring claim is made at this checkpoint.
