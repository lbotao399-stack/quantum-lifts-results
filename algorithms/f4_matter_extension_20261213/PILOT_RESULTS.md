# An exact complete scalar and differentiated-scalar pilot

**The entire two-dimensional input of colour type `(0,0,0,8)` has native
differentiated-scalar rank two and kernel zero.** Both scalar copies are
retained, paired with the unique certified ghost copy. The full marked
ghost factor in this type has only the output colour type `(1,0,0,6)`.
An independently verified native coordinate minor is

\[
\det\begin{pmatrix}
21835008/77&1364688/385\\
-59292/55&-729/55
\end{pmatrix}
=\frac{1326476736}{21175}\ne0.
\]

This result decides the complete two-variable pilot. **It does not remove
these two variables from the full system:** nine other input types can
feed the same output. Their 1115 variables remain coupled to the pilot,
for **1117 possible input variables** in this output block. No third or
fourth differential, full classical rank, or score increase is claimed.

## Every scalar copy is constructed

The nine-scalar flavour-singlet space has shape `(3,3,3)`. It is the joint
kernel of the two adjacent one-box transfers in

\[
\Lambda^3\mathfrak f_4\otimes
\Lambda^3\mathfrak f_4\otimes
\Lambda^3\mathfrak f_4.
\]

Indeed, view the three exterior factors as three auxiliary species of
degrees `(3,3,3)`. This is auxiliary `SL(3)` weight zero. An integrable
module with a vector of weight zero killed by both simple lowering
operators has that vector in its trivial summands. Exterior
Schur--Weyl decomposition identifies those summands with shape `(3,3,3)`.
This gives literal kernel equations on the complete tensor product; no
cochain selection operator is used.

The first exterior cube has the five complete, multiplicity-one colour
types already proved from the native Lie table. Contracting a highest
tensor against each first-factor lowest line gives an ordered pair of
exterior-cube polynomials. Every such coordinate must obey the complete
simple-root presentation of its first factor. The calculation retains all
five factors and all native words at the required weights:

| First exterior-cube type | Raw ordered pair seeds | After all highest relations | After second/third transfer |
|---|---:|---:|---:|
| `(0,0,0,0)` | 0 | 0 | 0 |
| `(0,0,0,2)` | 53 | 1 | 1 |
| `(0,1,0,0)` | 26 | 1 | 0 |
| `(2,0,0,0)` | 12 | 1 | 1 |
| `(0,0,2,0)` | 989 | 33 | 9 |
| **Total** | **1080** | **36** | **11** |

The remaining first/second transfer has **rank 9 on these 11 coordinates**.
Both exterior-square lowest types `(1,0,0,0)` and `(0,1,0,0)` are tested,
with every spectator coordinate. Thus its kernel has dimension

\[
11-9=2.
\]

The two resulting scalar tensors have 964 nonzero extremal coordinate
rows. They independently satisfy every highest relation and both adjacent
transfers. A nonzero coordinate minor proves their independence. The
independently established complete scalar character gives multiplicity
two in this type, so these are **all** scalar copies, not a tensor ansatz.

## Complete native marked map on the pilot

The generator constructs every adjoint-coupled scalar marked factor, using
the original bracket on one marked scalar and retaining the other eight
scalar colours. The six admissible output highest types are:

| Output colour type | Adjoint coupling multiplicity | Nonzero scalar coordinate rows | Scalar factor rank |
|---|---:|---:|---:|
| `(0,0,0,8)` | 1 | 3245 | 2 |
| `(0,0,1,6)` | 1 | 23452 | 2 |
| `(0,0,1,7)` | 1 | 955 | 2 |
| `(0,1,0,6)` | 1 | 4761 | 2 |
| `(1,0,0,6)` | 1 | 60235 | 2 |
| `(1,0,0,8)` | 1 | 88 | 1 |

These are scalar factors; each must still be paired with its actual ghost
factor. The complete ghost mark is reconstructed exactly, in all 52
colours, from the single output `(1,0,0,6)`. In the native highest-coordinate
convention its ghost word is `(20,21,45,47)` and its coefficient is **1**.
The highest adjoint input colour is **38**. All other output factors of
the complete ghost map are zero: the reconstruction from this one output
equals the full saved four-row ghost tensor, with no residual.

The resulting native map on the two scalar/ghost pairs is therefore exactly
the `(1,0,0,6)` scalar factor. Its full 60235 rows agree in the two
implementations. The following two rows already give the displayed minor.

The first field labels the contracted lowest type of the unmarked first
scalar triple, in the five-type order in the preceding table. The second
field is the marked colour. The next two fields are respectively the
unmarked second scalar triple and the remaining scalar pair in the marked
third triple. The final field is the surviving four-ghost word; the first
three-ghost factor is contracted against its native lowest line
`(11,12,42)`. All indices are the original **zero-based 52-colour indices**.

| First-triple branch | Marked colour | Second scalar triple | Remaining scalar pair | Four-ghost word | Column 1 | Column 2 |
|---:|---:|---|---|---|---:|---:|
| 1 | 0 | `(19,20,45)` | `(46,47)` | `(20,21,45,47)` | `21835008/77` | `1364688/385` |
| 4 | 0 | `(0,19,47)` | `(20,47)` | `(20,21,45,47)` | `-59292/55` | `-729/55` |

The two columns are the complete scalar basis stored in
`pilot-scalar.txt`, paired with the original unique ghost column. Neither
column is rescaled after the marked calculation. In particular the
determinant is a literal rational coordinate determinant in the stated
native basis, not a modular rank extrapolation.

## Independent construction and checks

[scalar_pilot.cpp](scalar_pilot.cpp) constructs the full scalar basis from
all 1080 seeds, then builds all six marked factors.
[scalar_pilot_review.py](scalar_pilot_review.py) shares no C++ action,
elimination, or recurrence code. It:

1. Reconstructs all five exterior-cube and both exterior-square lowest
   lines directly from native simple-lowering equations using rational
   elimination. It computes their invariant pairings from ordered tuples.
2. Checks the two scalar tensors on every highest equation and both
   adjacent transfers, and proves independence against the complete
   independently known scalar multiplicity.
3. Reconstructs the adjoint coupling and literal marked scalar action for
   output `(1,0,0,6)` using native brackets, tuple exterior signs, and an
   independently implemented Casimir recurrence. **All 60235 rational
   coordinate rows agree**, including every zero cancellation.
4. Reconstructs the full saved ghost mark from its one output highest
   vector, checks equality in every colour, and fixes its coefficient to
   exactly one in the original metric.
5. Evaluates the stated two-by-two determinant and enumerates every
   possible input type feeding the same output.

[Production receipt](scalar-pilot-build.json) and
[independent receipt](scalar-pilot-review.json) contain hashes, all exact
counts, the native minor coordinates, and resource measurements. The
registration predates these computations:
[PILOT_REGISTRATION.json](PILOT_REGISTRATION.json).

## The complete possible coupling into this output

The adjoint highest-weight presentation was tested for all 97 input types
with nonzero certified ghost multiplicity. Exactly the following ten can
feed `(1,0,0,6)`. Every adjoint coupling multiplicity in this table is one.
These are complete **representation routes**, not assertions that every
actual ghost factor is nonzero.

| Input type | Scalar copies | Ghost copies | Possible input variables |
|---|---:|---:|---:|
| `(0,0,0,6)` | 37 | 2 | 74 |
| `(0,0,0,8)` | 2 | 1 | 2 |
| `(0,0,1,5)` | 44 | 1 | 44 |
| `(0,0,2,4)` | 39 | 3 | 117 |
| `(0,1,0,4)` | 118 | 1 | 118 |
| `(1,0,1,4)` | 100 | 3 | 300 |
| `(1,0,1,5)` | 16 | 1 | 16 |
| `(1,1,0,4)` | 51 | 2 | 102 |
| `(2,0,0,4)` | 113 | 3 | 339 |
| `(2,0,0,6)` | 5 | 1 | 5 |
| **Total** | **525** | | **1117** |

The global marked equation contains all these terms. A cancellation
between distinct input types is permitted. The pilot minor therefore
does not by itself give a reduction of the global 30112-dimensional
unknown space. Both old homogeneous dual coordinates and both composed
compatibility rows also remain required in the complete dual extension.

## Reproduction

With Python 3, python-flint, GNU C++17 and GMP, run from the repository root:

```sh
python -B algorithms/f4_matter_extension_20261213/scalar_pilot.py --work /tmp/f4-scalar-pilot
python -B algorithms/f4_matter_extension_20261213/scalar_pilot_review.py
```

To review the committed candidates without rebuilding them, run only the
second command. The archive contains both scalar columns, every one of
the six marked scalar factors, and the production summary:

[data/scalar-pilot-0008.json.gz](data/scalar-pilot-0008.json.gz),
**983603 bytes**, SHA-256
`625f6aa4bbd2e5863767044b384b46b7b90aacfaed6d8fe9a73a0f8c5666f03f`.

`--package-existing` merely packages outputs of an already executed and
recorded run; the committed producer receipt explicitly records that mode.
The independent calculation verified the actual candidates after that run.

## Concrete next construction

For all 97 needed types, the direct first-exterior-cube construction has
61950188 raw seed coordinates; its largest type `(1,0,1,0)` has 4170672.
The ten types above alone have 710347 raw coordinates. Running the dense
pilot solver unchanged on these sizes is inappropriate.

A smaller exact generation uses all 202 already constructed copies of
shape `(2,2,2)`, tensors each with the complete exterior cube, and imposes
the remaining adjacent transfer. The native Casimir recurrence reconstructs
the coupled highest tensors from their full exterior-cube seeds. This
uses 16576 raw seed coordinates for the ten types above, before their
highest relations, instead of 710347. The remaining transfer and marked
equations still require complete streamed assembly; those ten-type
computations are not part of this completed pilot certificate.
