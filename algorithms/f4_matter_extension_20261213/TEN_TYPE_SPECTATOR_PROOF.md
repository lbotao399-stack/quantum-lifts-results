# Complete spectator coordinates and their exact native inverse

The differentiated-scalar map for output **(1,0,0,6)** can be evaluated in
the complete two-column scalar spectator basis. That basis has **53
irreducible types and 202 copies**. Every representation and multiplicity
is retained. This is a complete coordinate identification with an explicit
inverse. The native trace metric and the cochain normalization are unchanged.

The factorization has passed two full controls:

| Complete input | Scalar copies | Spectator coordinate rows | Original native marked rows | Exact comparison |
|---|---:|---:|---:|---|
| (0,0,0,8) | 2 | 988 | 60235 | All 3061637 bytes equal |
| (0,0,0,6) | 37 | 1239 | 50121 | All 106271653 bytes equal |

`ten-type-factored-controls.json` pins the implementation and both output
hashes. No coupled rank is inferred from these controls.

## Complete scalar tensors without a redundant expansion

The pinned `exactscalar.h` constructs all 202 copies of the full
two-column shape (2,2,2). For each of the ten input highest weights, tensor
every one of these complete representations with the entire exterior
cube. The native highest-vector theorem in
`../f4_seventh_extension_20261212/TENSORS.md` identifies the highest vectors
with the complete cube-weight space subject to all four raising-power
equations. `kq` solves that entire space exactly. Each spectator copy gets
every resulting coupling.

The total highest domains of the ten inputs have dimensions

\[
296+11+496+391+1276+1063+181+482+979+33=5208.
\]

The first adjacent scalar transfer already vanishes on the full
two-column spectator. The remaining adjacent transfer is formed on every
native coordinate, with all spectator types and copies summed before an
equation is tested. Modular pivots select actual rational equations only.
The exact rational nullspace has a free-coordinate identity minor, so its
columns are independent. `ten_type_transfer_check.cpp` merges **every
original transfer row** and checks every nullspace column exactly.

Consequently the selected-row lower rank and the full native upper rank
coincide. The complete scalar multiplicities are

\[
37+2+44+39+118+100+16+51+113+5=525.
\]

They agree with the independent complete scalar character. The scalar
tensors are fully specified by the complete spectator tensors, the full
highest seeds, the native Casimir recurrence, and the integer kernel.
Writing every resulting nine-scalar coordinate to `scalar.txt` is an
equivalent expanded representation. The four already completed expanded
files and their full native checks are preserved.

## Why the marked map acts only on the third cube

Use the original invariant bilinear form. For a negative-root operator,
its action on the lowest spectator line is zero. Invariance therefore
moves its action off a spectator being contracted against that lowest
line, giving zero. On a tensor product, every lowering operator in the
adjoint coupling recurrence consequently acts only on the third exterior
cube after this contraction. This remains true for every ordered product
of lowering operators.

The scalar bracket marking also acts only on that third cube. Thus its
complete spectator coordinate is obtained by applying the native `xs`
operation directly to the full cube seed, then multiplying by every
integer-kernel coefficient in the original order. The order is spectator
type, cube coupling, spectator copy, scalar copy. No spectator copy is
identified with another.

`factor()` in `ten_type_factored.cpp` enumerates all 53 types and checks
the original plan manifest, each coupling count, every copy count, every
offset, and the full 5208-column total across the ten inputs. It also
checks the entire spectator highest presentation on the resulting marked
cube factor, acting on both the marked colour and the remaining scalar
pair.

Each output file has a two-integer header: scalar column count and
nonzero row count. A row contains the spectator type index, spectator
copy index, marked native colour, remaining scalar-pair bit mask, and
every scalar coefficient. Spectator type indices follow the 53-type
native table in `extra.dat`; copies follow the complete `sq` basis.

## Explicit inverse to every original native row

Fix a spectator type and one of the five first-exterior-cube branches.
The complete native two-column tensor for every spectator copy is already
given by `sq`. At the highest spectator weight, the inverse multiplies
that native tensor by the corresponding complete marked seed, summing
every spectator copy.

At every lower spectator weight, the native Casimir recurrence reconstructs
the tensor. Its denominator is the spectator Casimir minus the Casimir
of the total output weight minus the weight of the marked colour and
remaining pair. Its numerator sums every positive root with the original
twice-inverse-metric entry, the literal raising action on the marked
colour and pair, and the opposite lowering action on the spectator.
The exterior signs are the native insertion and removal signs. In the
first-cube lowest coordinates, the latter lowering acts on the entire
second cube. The zero-denominator boundary is exactly the prescribed
highest seed; all other forbidden weights give zero.

`InverseSpectator` implements this recurrence and visits all **52 marked
colours and 1326 exterior pairs**, for every used spectator type and
all five first-cube branches. The resulting coordinates are exactly the
original row labels: first-cube branch, marked colour, complete second
cube, and remaining third-cube pair. The native two-column basis is
independent and complete, and the highest-seed construction has this
inverse. Hence the spectator representation and the original native map
have identical kernels and ranks.

The complete 37-copy control exercises multiple spectator types and
copy multiplicities. Its direct marked calculation and this independent
reconstruction give the identical 50121-row file. The complete two-copy
control additionally agrees with the previously independently verified
pilot.

## Remaining coupled equation

All ten input types must still be summed on the same spectator row
labels. The separately certified 18 ghost coefficients map all **1117
original variables** onto **525 scalar combinations**. The **592 explicit
ghost-kernel directions remain present**. Any additional cross-type kernel
must be lifted back to all 1117 original coordinates.

This is one complete output block of the larger 30112-coordinate problem.
The two old homogeneous dual coordinates and both compatibility rows
remain required. Neither the complete coordinate identification nor the
controls earn score credit by themselves.
