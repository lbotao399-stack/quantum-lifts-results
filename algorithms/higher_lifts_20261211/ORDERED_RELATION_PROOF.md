# Complete ordered relation presentation at the SO(19) first image

The existing parameters are unchanged: `N` is the defining orthogonal
colour dimension, `p` is the power of the native glueball `S`, and `r` is
the incoming order of the candidate source. The statement below concerns
`r` odd, `r>=3`, `p>=r+3`, and `N=p+2r-1`. In particular it includes the
registered SO(19) candidate `p=10,r=5`.

The mathematical input is the complete orthogonal determinant-relation
statement and its path interpretation already used in
[`SFT_STRAIGHTENING.md`](../structural_reduction_20261204/SFT_STRAIGHTENING.md).
The new statement extends its scalar degree. It concerns the image of the
finite-relation ideal **in the whole stable ordered classical quotient**.
It does not identify the raw relation space with its ordered image, and it
does not decide the first image of the fifth-order source.

## 1. All lower whole-weight finite kernels vanish

The first image has the full native weight

\[
(p-r+1,p-r+1;r-1,r-1,r-1)
\]

and length `2p+r-1`. Removing the `N+1` antisymmetric determinant edges
leaves at most

\[
(2p+r-1)-(N+1)=p-r-1
\]

ordinary edges. There are at most three single-letter paths per odd dotted
species. All nonsingle paths and all closed components contain at most
twice as many odd letters as ordinary edges. Consequently

\[
6+2(p-r-1)=2p-2r+4
\]

is the maximum number of odd letters, while the target requires
`2p-2r+2`. The difference is exactly two.

At each subsequent target the dotted counts each increase by one, each
scalar count decreases by one, and the total letter length decreases by
one. The available odd-letter maximum therefore decreases by two while
the required count increases by two. Already at the next target the
maximum is `2p-2r+2` and the required count is `2p-2r+4`; the deficit then
increases by four at each step. Thus **every later first-jet target has no
finite specialization kernel in its entire native weight**, including all
Taylor types and all spin/flavour representations.

For SO(19) this gives the complete table:

| Scalar degree per flavour | Dotted degrees | Length | Ordinary edges | Required odd letters | Maximum odd letters |
|---:|---|---:|---:|---:|---:|
| 4 | `(6,6)` | 24 | 4 | 12 | 14 |
| 3 | `(7,7)` | 23 | 3 | 14 | 12 |
| 2 | `(8,8)` | 22 | 2 | 16 | 10 |
| 1 | `(9,9)` | 21 | 1 | 18 | 8 |
| 0 | `(10,10)` | 20 | 0 | 20 | 6 |

These are whole-weight bounds; the optional full Taylor-Ward assumption is
not used.

## 2. Straightening the full ideal

In the complete first-jet quotient, adjacent graded interchanges are the
literal classical images of second jets. They may be performed inside
any open path of an orthogonal determinant identity. A path with a repeated
odd letter then vanishes. Each remaining path contains at most one plus
and one minus first jet. The only repeatable nonsingle path that saturates
the odd-letter/edge bound is the mixed two-ghost path with the auxiliary
identity, in its original native orientation.

The allowed capacity difference is two. Losing a single-ghost endpoint
slot costs one. A mixed scalar/ghost path costs one. A two-scalar path,
a scalar/two-ghost path, or a closed `S` factor costs two. Every longer
sorted path or other closed component costs more than two. This lists all
possible exceptions to the repeatable mixed path.

The existing eight exceptional cores are therefore still exhaustive:

| Native core | Additional unmarked mixed paths | Components |
|---|---:|---:|
| `('pm','pm')` | `p-r-3` | 9 |
| `('pm','ss')` | `p-r-3` | 9 |
| `('ps','ms')` | `p-r-3` | 9 |
| `('pm','ps')` | `p-r-3` | 9 |
| `('pm','ms')` | `p-r-3` | 9 |
| `('pms',)` | `p-r-3` | 9 |
| `('pm',)` | `p-r-3` | 1 |
| `('closed',)` | `p-r-3` | 1 |
| **Complete presentation** | | **56** |

The separately marked paths in each core retain their old factorials and
signs. Only the stated extra paths use the commuting unmarked coefficient.
At `p=10,r=5` there are precisely two such extra paths. All rows are genuine
finite identities: their Pfaffian degrees are 20, except the single
`('pm',)` row, whose degree is 21. Both exceed 19.

This is a presentation of the whole ordered image at balanced dotted weight
and scalar flavour singlet. In particular it is not a selection of the
`(6,6,3,3,3,3)` Taylor block. None of the other Taylor components in the
published ten-type inventory is discarded before passing to the full
classical quotient.

## 3. Scalar completeness at the higher degree

The three original single-scalar auxiliary directions are the columns of
the existing scalar-marker matrix `X`. At most two additional scalar slots
can occur in the exceptional paths just listed. On the dense set where
`X` is invertible, every additional scalar direction is a linear combination
of these three columns. A flavour-singlet polynomial with `r-1` copies of
each scalar flavour has determinant character `det(X)^(r-1)`. Multilinearity
in the exceptional slots means that the three original auxiliary choices
for each of those slots span all coefficients. Multiplying out gives a
polynomial identity, so it continues to singular `X` as well. More explicitly, substituting each exceptional direction as `X` times its coefficient vector contributes at most two inverse matrices upon reversal. Writing the inverse with its adjugate gives at most two determinant denominators. The original determinant-fourth factor leaves at least determinant-square, so the continuation is polynomial. The three basis choices for each coefficient vector recover every multilinear coefficient.

The unnormalized determinant contraction is nonzero: direct integer coefficient multiplication gives

\[
\left.\det(\partial_X)^4\det(X)^4\right|_{X=0}
=\frac{4!\,5!\,6!}{2}=1{,}036{,}800.
\]

Thus the existing native coefficient contraction retains these invariant
components with its original nonzero normalization; no component is
removed by a zero contraction.

Consequently the same nine scalar-direction components per exceptional type
remain complete when the original determinant-square contraction is
replaced by the determinant-fourth contraction for SO(19). The executable
constructor makes exactly that replacement, increases the scalar letter
count by six, and preserves the original odd-marker ordering and all
separately marked path coefficients.

The determinant contraction defines actual invariant finite relations. No
endomorphism onto a Taylor, colour, cohomology or dotted-spin subspace is
constructed or applied. All balanced dotted components remain in the
56-row presentation. The mathematical path argument is uniform in the
stated odd-order family; the current executable uses the inherited
radix-eight scalar encoding and explicitly accepts scalar grades two
through seven only. Flavour invariance of the source and of the native
operations is the existing hypothesis needed when testing the singlet
pure-glueball target.

## 4. What a full higher-page dual must still prove

For a path interchange involving a ghost, the primitive contains at most
one scalar slot in its second jet. The other input of the first quantum
operation is a first jet; the required three scalar slots are absent.
Thus its first quantum image is zero.

For an interchange of two scalars, the primitive is a genuine finite
orthogonal determinant identity. Its first quantum image is another finite
identity, now in the next whole weight of Section 1. That specialization
kernel vanishes, so this image is already zero as a stable polynomial.

Therefore a **fully verified** next adjoint satisfying its complete native
chain identity is unaffected by these interchanges. The argument permits
the complete ordered presentation to be used for that adjoint. It does not
supply the adjoint, its entering-column checks, or its descended final
pairing. Those remain separate required calculations.

Likewise, all 59169 stable ordered coordinates must be retained when deciding
whether the actual first image belongs to the 56-row span. A minor on the
155 bilinear coordinates is an exact lower bound only. The raw character
inventory of 195 predecessor and 81 terminal relations is compatible with
a much smaller ordered image: classical images are killed by the quotient.
No raw differential rank follows from the ordered rank.

## 5. Ordinary trace coefficients and the exact flavour equations

Each occurrence of a scalar of flavour `i` in the native path catalogue is
coupled to row `i` of the same auxiliary-marker matrix `X`. The fixed indices
in an exceptional-path recipe label auxiliary columns, not scalar flavours.
Changing the three scalar flavours is therefore exactly compensated by the
inverse change of the three rows of `X`, before any colour trace is ordered.
The determinant-fourth differential transforms with determinant character
four. Every one of the 56 resulting raw relations is consequently invariant
under determinant-one flavour changes. This proves the invariance of each
entire row, including every trace-factor signature and every balanced dotted
component; it is not inferred from selected coefficient values.

The native Pfaffian expansion is the exponential of one half of its trace
logarithm. Repeating an even trace factor `m` times therefore contributes
the ordinary exponential coefficient `1/m!`. The inherited
`commuting_coefficient` divides by exactly these repeated-factor factorials.
Odd trace factors are anticommuting and cannot repeat. Thus the stored
coefficients multiply ordinary ordered trace monomials, not divided powers.
Replacing scalar flavour two by flavour one in a trace contributes its
scalar-two exponent, and replacing flavour three by flavour two contributes
its scalar-three exponent. Applying the derivative to a product sums over
every trace-factor position, including every repeated even factor. Graded
sorting then supplies precisely the signs used in `invariant_frame.py`.
These are the full native raising equations for this coefficient convention.

The executable frame construction groups the full ordered weight only by
the multiset of scalar counts and ghost counts of its trace factors. Both
flavour raising operations preserve these signatures. Inside every block,
an exact modular matrix rank is a lower bound for its rational rank. The
script also constructs rational kernel columns with distinct unit free
coordinates and checks every original integer raising equation exactly.
Those independent rational columns give the matching upper bound. It follows
that the stored kernel is complete and restriction to its listed free
coordinates is injective. Every remaining ordered coefficient is recovered
by the explicitly stored rational columns.

The six complete ordered Hilbert coefficients at the SO(19) target are

\[
59169-52094-52094+41942+38606-35318=211.
\]

This character identity is an independent dimension check. The decisive
frame certificate still requires all 234 block ranks, all rational kernel
columns, and all exact residual checks. Once that certificate is complete,
evaluating every native relation on all 211 injective coordinates determines
its entire 59169-coordinate row. No rank claim follows from a partial frame,
a minor alone, or the character dimension alone.
