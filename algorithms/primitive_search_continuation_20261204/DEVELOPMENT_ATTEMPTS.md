# Development attempts and exact run scope

These are development calculations, not a sealed Pro-budget or speed trial.
No unsuccessful path is retrospectively removed from resource or discovery
history. The complete accepted mathematics uses the full certified complex and
all Pfaffian identities, not an unfinished native matrix scan.

| Attempt | Outcome | Mathematical use |
|---|---|---|
| Complete formal lengths 10,11,12, then 13 | Completed | All bases, Q0 images, exact rank bounds and complete target stable quotient |
| Native matrix relations at length 11 | First three blocks completed: 7+24+19=50 identities; remaining work interrupted with exit 130 | Independent comparison only |
| Native matrix relations at length 12 | First block completed: 62 identities; second frame found but its bounded-CRT relation proof interrupted with exit 130 | Independent comparison only |
| Direct unblocked Pfaffian length 11 | Completed 188 identities | Complete middle finite identity space |
| Duplicate blocked Pfaffian length 11 | Stopped with exit 130 after four blocks, once the complete unblocked bank finished | No independent complete-bank or speed claim |
| Blocked Pfaffian lengths 10 and 12 | Completed 67 and 183 identities | Complete adjacent finite identity spaces |
| Full source representative expansion for connecting quotient | Exact complete projection and intersection saved; replaced by compressed coordinate method | All homogeneous freedom retained; avoid redundant expansions |
| Boundary-image sampling in full word coordinates | Interrupted with exit 130 after a partial image span | No completeness or performance claim |
| Boundary-image sampling in the certified target frame | Reached 120 independent images, short of the needed 121, then interrupted with exit 130 | Failure retained; complete 188-source bank used instead |
| Raw registered parent transport | Finite closed non-exact fortuitous class, reverse scalar 72; first flavour raising equation nonzero | Failure of literal highest weight retained |
| Exact flavour highest projector | All raising equations zero; reverse pairing 72 | Explicit projected parent, without a primary claim |
| Eight complete factor channels | All finite/universal image ranks equal | Complete proper-product proof with the separately stated degree-nine case |
| Descendant lowerers | All eleven actions and five compact highest components computed | Separate finite-identity witnesses and independent review required |

The original native convention control in
`../sp4_discovery_20261204/PARENT_TRANSPORT_CONVENTION_CORRECTION.json` predates
the parent construction and rejects the missing suspension sign. It remains a
failed convention control, not a change made to fit a candidate answer.

## Commands used

The original workspace root was `/workspace/scratch/c0d48564d12b`. The paths are
output checkpoints; the portable data packet contains their full mathematics.
The complete generic formal construction uses `--weight 3 3 7 0 0 --rank 4`
and lengths `10 11 12 13`. Inspect the checked-in command-line help for the
formal-map output arguments, since early snapshots used fixed defaults.

The complete finite quotient used:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/symplectic_relations_20261204/compressed_quotient.py \
  --work /workspace/scratch/c0d48564d12b/sp4-formal \
  --middle /workspace/scratch/c0d48564d12b/sp4-pfaffian-y11.json.gz \
  --target /workspace/scratch/c0d48564d12b/sp4-pfaffian-y12.json.gz \
  --output /workspace/scratch/c0d48564d12b/sp4-compressed-quotient \
  --centre 11 --rank 4 \
  --projection /workspace/scratch/c0d48564d12b/sp4-identity-quotient/identity-projection.pkl.gz

python -B algorithms/primitive_search_continuation_20261204/project_parent_highest_weight.py \
  --parent /workspace/scratch/c0d48564d12b/sp4-parent-transport/parent-polynomial.pkl.gz \
  --certificate /workspace/scratch/c0d48564d12b/sp4-compressed-quotient/compressed-certificate.pkl.gz \
  --output /workspace/scratch/c0d48564d12b/sp4-highest-parent

python -B algorithms/primitive_search_continuation_20261204/factor_channels.py \
  --output /workspace/scratch/c0d48564d12b/sp4-factor-channels

python -B algorithms/primitive_search_continuation_20261204/descendant_actions.py \
  --parent /workspace/scratch/c0d48564d12b/sp4-highest-parent/highest-parent.pkl.gz \
  --output /workspace/scratch/c0d48564d12b/sp4-descendant-actions

python -B algorithms/primitive_search_continuation_20261204/descendant_highest_components.py \
  --inputs /workspace/scratch/c0d48564d12b/sp4-descendant-actions \
  --output /workspace/scratch/c0d48564d12b/sp4-descendant-components

python -B algorithms/primitive_search_continuation_20261204/solve_lowering_identities.py \
  --index 0 \
  --components /workspace/scratch/c0d48564d12b/sp4-descendant-components \
  --output /workspace/scratch/c0d48564d12b/sp4-descendant-identity-preimages
```

The other explicit lowering solves use indices `1`, `2`, and `3`. Each records
every selected Pfaffian recipe, exact rational coefficient, complete identity,
complete universally closed corrected lowering, source hashes, and resources.
An incomplete sampled span is never used as an obstruction certificate.
