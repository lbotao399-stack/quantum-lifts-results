# Literal full-cubic candidate handoff

This packet defines **4096 fresh four-cubic terminal recipes** in the original
52-dimensional native F4 basis. It has evaluated **zero finite-colour network
candidates** and makes **no new rank, saturation, source-completeness or score
claim**. The finite family may help supply directions missing from a trace
bank; its eventual contribution must be established by exact native evaluation.

The permitted inputs are the unmodified public full cubic and the original
native metric/matrices. All four cubic vertices and all six inverse-metric
edges have coefficient one. The cubic metadata `k=28/3` is never used as a
divisor. No historical selected row, colour decomposition or projector enters
the construction. The provenance and hashes are in `DEFINITION.json`.

## Completed exact controls

| Check | Result |
|---|---:|
| Original cubic nonzero entries | 294 |
| Full cubic-invariance coordinates under all 52 generators | 913952 |
| Full metric-invariance coordinates | 35152 |
| Metric-inverse coordinates | 676 |
| Metric determinant | 3 |
| Fresh open half patterns | 240 |
| Joining permutations represented | 24 |
| Deterministic candidate recipes | 4096 |
| Free edge-word Q0 controls | 4 complete recipes |
| Source / terminal collected terms in each controlled recipe | 10368 / 20736 |
| Finite-colour candidate evaluations | 0 |

The input check used 1683951388 CPU ns and 11010048 bytes peak process RSS.
The candidate generation and symbolic checks used 2025324928 CPU ns and
31338496 bytes peak process RSS. These were development controls, not a
prospectively registered production trial. Their resource counters are
separate processes and do not claim an aggregate memory measurement.

## Handoff interface

`generate_candidates.py:literal_edge_words(candidate, halves, preimage=False)`
returns signed literal four-edge words. Setting `preimage=True` replaces only
the left commutator by the original native second jet. Applying the original
`Q0 Y_ij = X_i X_j - X_j X_i` produces the terminal network with coefficient
one. `PROOF.md` specifies all contractions, the epsilon signs, and the exact
highest-weight and gauge-invariance arguments.

On the lower left tensor, transpose the already formed commutator. On the
right arm, reverse chronological operator **blocks**, preserving the order
inside each expanded commutator. These conventions are essential for an
independent direct-graph contraction.

A future evaluator and a separate bounded production plan remain to be
written and frozen. They must retain all 208 native terminal derivative
coordinates, account for all fourteen first-jet occurrences, independently
check literal scalar derivatives, and preserve exact rank certificates and
all attempted dependencies. This packet does not authorize an unbounded
scan or imply that this restricted four-cubic family spans the 704-dimensional
terminal space.
