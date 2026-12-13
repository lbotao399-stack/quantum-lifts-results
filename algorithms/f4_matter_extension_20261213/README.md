# Complete native factors for the F4 differentiated-scalar equation

The complete four-to-three ghost factors are now explicit over the rationals.
The calculation retains **all 182 input ghost columns in all 190 scalar
types**, including types whose ghost multiplicity is zero. It supplies
**685748 nonzero coordinate rows and 1268459 nonzero rational coefficients**
for the differentiated-scalar part of the third incoming seventh-power
calculation. These are tensor coefficients, not differential ranks.

The complete nine-scalar highest tensors and their contraction with these
factors remain required. The canonical score receives **zero new points**.
Both old homogeneous dual directions and both composed compatibility rows
remain mandatory in the subsequent solve.

## The missing map is given literally

Use the original metric and exterior conventions of
[the complete four-ghost calculation](../f4_to80_20261213/README.md).
The existing spaces `A4` and `A3` are the bracket kernels in the exterior
fourth and third powers, of highest weights `(0,0,2,1)` and `(0,0,2,0)`.
Their complete irreducibility checks are in the
[independent native review](../physical_to80_20261213/F4_REVIEW.md).

For each certified ghost highest vector, reuse the earlier contraction
notation `f_a`: it is contraction of the first four-ghost leg against

\[
e_a\wedge(11,12,42).
\]

The surviving second leg is an actual four-ghost exterior polynomial.
Its rational coefficients are reconstructed in every one of the 52
colours with the native Casimir recurrence. At colour 18 the contraction
is precisely the original seed: sorting `(18,11,12,42)` into
`(11,12,18,42)` has positive sign.

For marked colour `b`, the saved vector is exactly

\[
\boxed{\sum_{a=0}^{51}B^{ab}f_a.}
\]

The old integer input table stores `2 B^{ab}`. The output denominator
therefore includes the factor two; no differential or cochain is rescaled.
Multiplying the saved vectors by the original metric recovers **every**
`f_a`, including the entire original seed and its identity minor. Thus no
ghost copy or homogeneous input direction is removed by this operation.

This is the native interior-multiplication map on the first ghost factor,
with its adjoint colour index retained. Interior multiplication takes `A4`
to `A3`: contracting another exterior slot commutes with the pairwise
bracket operation on the remaining slots. The marked output consequently
lies in

\[
A_3\otimes\mathfrak f_4\otimes A_4.
\]

Only the first `A3` lowest line is stored. This is a complete highest-tensor
coordinate system: a highest tensor with irreducible first factor `A3` is
uniquely determined by that contraction and the lowest-weight presentation.
The four exact raising-power equations on the marked adjoint and the
remaining exterior leg have exponents **1, 1, 3, 1**. All 728 columnwise
equations vanish. This is the `A3` presentation required by the marked map;
it differs from the `A4` presentation of the original ghost seeds.

The original ghost tensors have equal dotted degrees `(4,4)` and dotted
spin zero. Their second differentiated-scalar mark is obtained by exchanging
the two ghost legs with the native exterior ordering. The rotation
`U -> V, V -> -U` contributes `(-1)^4=1`, and moving four ghosts past four
ghosts contributes `(-1)^16=1`. Thus this exchange introduces no additional
sign. No additional dotted sector is omitted.

## The exact equation consuming the factors

Reuse `T_a` and `D_b` from the
[native marked-map construction](../f4_seventh_extension_20261212/TENSORS.md#one-adjoint-recoupling-of-the-marked-equation).
On a marked exterior scalar triple, `T_a` is the literal bracket map

\[
x_1\wedge x_2\wedge x_3\longmapsto
\sum_{i=1}^{3}(-1)^{i-1}[e_a,x_i]\otimes
x_1\wedge\cdots\widehat{x_i}\cdots\wedge x_3.
\]

`D_b` is interior multiplication by `B(e_b,-)` on the chosen first-ghost
leg. The complete differentiated-scalar equation is still

\[
\sum_{a,b=0}^{51}B^{ab}T_a\otimes D_b=0
\]

on the terminal covector. The two unmarked scalar triples and the untouched
four-ghost leg remain spectators. With nine scalars the scalar flavour
singlet has shape `(3,3,3)`: retain its complete 16151 copies. Products of
three alternating scalar triples span its full flavour contraction space.
Marking any one of the nine slots can be moved to the displayed triple by
permuting whole triples and their alternating entries, with the indicated
signs. Hence the same local formula covers all marked scalar sources.

For every scalar/ghost pair of equal colour type, pair their *full*
irreducible tensors with the original invariant metric, and apply the
displayed map. In extremal coordinates, the present archive supplies the
entire ghost factor, with the colour `b` still free. The complete scalar
highest tensors, their marked images, and the invariant coupling supply
the other factor. Combining highest coordinates without the complete
invariant coupling would be invalid and is not done here.

After all such rows have been formed, the full membership problem remains
on `30112+2=30114` coefficients. The two added coefficients represent
**both** old homogeneous dual changes. Their composed compatibility rows
must both be included; their rank is not assumed from their number.
The scalar-bracket matter rows must also be matched to the complete
inhomogeneous functional. These obligations are unchanged.

## Exact certification and independent checks

[Registration](REGISTRATION.json) fixes the task and scope before the
calculation. [marked_ghost.cpp](marked_ghost.cpp) reuses the previously
verified complete rational ghost constructor, then performs the new literal
marked contraction. It checks all new weights, all four `A3` presentation
relations, and recovery through the original metric. The input rational
certificate has SHA-256
`75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c`.

[review.py](review.py) is separate Python integer/rational arithmetic. It
does not import the producer, its C++ headers, its bit-mask actions, its
elimination code, or its Casimir reconstruction. It uses ordered tuples
and inversion signs. Starting from the saved marked factors, it checks:

- every original seed coefficient and all identity minors;
- every literal Casimir recurrence in all 52 colours;
- every weight and every required `A3` raising-power equation;
- every remaining second-leg bracket equation;
- the complete mixed-bracket and dotted-spin transfer equations.

The native Lie data and the independently certified input ghost columns
are shared inputs. The original character computation and modular upper
dimension are inherited; this packet does not claim to rederive them.
Both implementations retain all 190 types and recover all 182 columns.

The completed independent replay reports:

| Check | Exact count |
|---|---:|
| Native marked coordinate rows | 685748 |
| Nonzero rational coefficients | 1268459 |
| Casimir recurrence rows checked | 674994 |
| Intermediate rows in the raising-power checks | 1188845 |
| Second-leg bracket rows | 213521 |
| Mixed-bracket rows | 76717 |
| Dotted-spin transfer rows | 146315 |
| Nonzero final residuals | 0 |

[Production receipt](build-receipt.json) records the measured build stages,
source hashes and exact output hash. [Independent receipt](review-receipt.json)
records every type and every new exact check. Their equation counts are
not asserted matrix ranks.

## Archive and reproduction

The deterministic compressed archive is
[data/marked-ghosts.txt.gz](data/marked-ghosts.txt.gz), SHA-256
`94beeb117dcfa05263aa99ad6ce9129b465f956e6f44a67fcc53333cf4bf28a4`.
Its compressed size is 9485727 bytes and its uncompressed size is 26979985
bytes. The first line gives 190. Every subsequent type begins with

```
lambda_1 lambda_2 lambda_3 lambda_4 ghost_columns scalar_copies rows denominator
```

Each following coordinate line contains an ordinary marked colour, a
four-ghost bit mask, and one integer numerator per input ghost column.
Divide every numerator in that type by its positive common denominator.
Types and rows are stored in deterministic increasing order. A
zero-dimensional type has no coordinate rows and denominator one.

From the repository root, using Python 3, GNU C++17 and GMP:

```sh
python -B algorithms/f4_matter_extension_20261213/build.py --work /tmp/f4-marked-replay
python -B algorithms/f4_matter_extension_20261213/review.py
```

The build authenticates the original archived inputs before compiling.
The review reads only the committed native input, the original rational
certificate, and the new factors. No private input or machine-specific
path is required.

This packet supplies previously unstored native differentiated-scalar map
factors. It does not supply the complete scalar factors, solve the matter
equations, or determine the induced third or fourth differential.
