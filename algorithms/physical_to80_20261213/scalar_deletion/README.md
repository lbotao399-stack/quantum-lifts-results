# Complete six-scalar deletion and transfer coordinates

All 53 irreducible types and all 202 copies of the `(2,2,2)` scalar space
have complete rational deletion maps. Every input maps to both
exterior-square branches against the entire exterior cube. All adjoint
couplings enter one simultaneous coordinate system. No component of an
input tensor is selected or discarded.

| Exact result | Value |
|---|---:|
| Complete source types | 53 |
| Complete source columns | 202 |
| Candidate output weights | 98 |
| Complete output highest columns | 172 |
| Nonzero adjoint-coupling types | 746 |
| Adjoint-coupling copies | 796 |
| Complete simultaneous coordinates | 2163 |
| Largest square | 132 |
| Literal rational coefficient equations | 630932 |
| Residual | 0 |

The source scalar tensors and the entire exterior-cube coordinate frame
come from the [complete literal scalar construction](../../f4_to80_20261213/scalar_presentation/).
The frame has all 22100 native columns and all five exterior-cube
branches. Its 104 literal wedge queries express every colour wedged with
both exterior-square lowest lines. Evaluating them requires 2033 frame
nodes including every ancestor; the other frame nodes do not occur in
these complete queries.

## Complete native construction

The first output factor has both labels `(1,0,0,0)` and `(0,1,0,0)`.
For each output highest weight, `target_seed.cpp` takes all native
exterior-cube words at the weight obtained by subtracting each label.
It imposes all four simple raising powers given by that label plus one.
There is no second-factor bracket restriction. All 98 target-weight
records, including their zero spaces, are preserved. Sixteen modular
kernels and exact rational equations with identity coordinate minors
establish the complete 172-column output basis.

Each scalar source is evaluated on all 104 wedge inputs by following the
literal positive-root paths in the full cube frame. This uses the
highest-tensor identity `f(Ev)=E f(v)` and includes every scalar copy.
`simultaneous.cpp` then constructs all adjoint-coupled intertwiner columns
and solves their coefficients together. Every square is nonsingular at
each of the sixteen declared primes, and every raw output coefficient is
checked in each run.

`exact.cpp` reconstructs the complete 104 native arrays afresh from the
rational scalar seeds and frame paths. It compares them with the entire
reconstructed rational map, checking 630932 coefficients. The last line is

```text
PASSED 53 202 630932
```

The rational map has maximum numerator and denominator sizes 49 and 52
bits. The exact replay used 18.171633 user seconds and 0.448172 system
seconds, with peak resident memory 145796 KiB on one processor.

## File interface

`target-kernels.json` stores all target weights. Each native seed-row key
is `(square_branch << 52) | cube_mask`, where square branches are ordered
`(1,0,0,0)`, `(0,1,0,0)`. The output multiplicity order is the identity
pivot-column order in that file.

`coordinate-layout.json` lists every source label and every adjoint
coupling, its integer adjoint seed rows, its target dimension, and its
offset. The map row order is

```text
offset + coupling_copy * target_dimension + target_column
```

`map-rational.dat` starts with 53. Each following record starts with the
four source-label integers, its simultaneous width, and its scalar-copy
count. It then contains that many rows, each containing the coefficient
of every source scalar copy. `map-candidate.json` contains the same exact
data and hashes of every modular input. The subsequent exact replay,
recorded in the receipt, certifies those coordinates.

The SHA-256 of `map-rational.dat` is
`9afc8d490a4e8d17e57f1372a4589f07d037d75fd2314ff8a07bee670cae4462`.

`raw-deletion.dat` starts with 53. Each record gives the four source-label
integers, the scalar-copy count, and the number of nonzero native rows.
Each row contains the adjoint colour, the encoded output branch and cube
mask, and all scalar-copy coefficients. Zero native rows have all
coefficients equal to zero. Both output branches and all 52 colours are
part of every record.

## Dual recurrence for the full nine-scalar transfer

Use the existing highest-weight labels, the native Casimir, and the
native metric. The stored adjoint seed has weight equal to the output
label minus the source label. Its highest evaluation is
`B(e_b, theta(seed))`. For a highest tensor in a source scalar copy
tensored with the exterior cube, the dual contraction at colour `b`
therefore has that coefficient multiplying the original seed when
`output_label - weight(e_b) = source_label`.

At the remaining weights, its denominator is
`c(source_label) - c(output_label - weight(e_b))`. The numerator is the
sum of the native `2 B^{EF}` times the positive-root action `E` on the
contraction labelled by `[F,e_b]`. The sign is positive. Nonpositive
denominators away from the prescribed lowest line give zero. This
recurrence follows from the diagonally ordered Casimir on the source
irreducible and the fact that every negative root kills the output
lowest line. It is not an assumed normalization of multiplicity Gram
matrices.

The transfer is the native inverse-metric sum of `e_a` wedged with these
colour-`b` contractions. Keeping the complete abstract target
multiplicity dual frame uses the stored map coefficients directly.
Using `2 B^{-1}` instead of `B^{-1}` multiplies the whole equation by
two and leaves its kernel unchanged.

The existing `(2,2,2)` equal-degree transfer condition kills both
directions between its first two exterior species. The commutator of
first-to-third transfer with second-to-first transfer is second-to-third
transfer. Consequently the new first-to-third equation and the old
scalar condition impose both adjacent simple transfers. Their complete
kernel is exactly the `(3,3,3)` scalar space; all 53 first-factor types and
202 copies are retained before solving it.

## Reproduction and scope

From the repository root:

```sh
python3 -B algorithms/physical_to80_20261213/scalar_deletion/replay.py --work /tmp/f4-scalar-deletion-replay
```

This restores and authenticates every archived input, reconstructs and
verifies the complete target basis, reconstructs the map, and runs the
full rational check. Python 3, SymPy, a C++17 compiler, and GMP are
required. Assertions must remain enabled.

These maps supply the next literal scalar equations. They do not by
themselves decide the third differential. The full matter and
differentiated-scalar system still has to retain all 30112 new parameters,
all five old dual-kernel columns, and both source compatibility conditions.
No score point is claimed here.
