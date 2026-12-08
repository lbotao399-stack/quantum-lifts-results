# Complete opened-colour coefficient identity

This package uses the existing auxiliary first jets, the six lexicographic
second jets, the full 26-dimensional F4 representation and all 52 native
generators. Their normalizations are unchanged. A middle cochain contains
twelve even first jets and precisely one odd second jet. Every recipe retains
the fourteen labelled Taylor slots and all four epsilon alternations of
heights `(4,4,3,3)`.

## Opening the unique odd matrix

In each summand of the finite Taylor alternation, exactly one trace factor
contains the second jet. All other matrix letters are even. Moving the second
jet to the end of that trace therefore gives

```text
tr(A1 ... As Yij As+1 ... Ak)
  = tr(As+1 ... Ak A1 ... As Yij).
```

The factors outside this trace are even scalar polynomials. Moving the marked
trace to the first position changes no Koszul sign. The implementation moves
the actual labelled slots before running the unchanged Taylor-slot validator;
it does not rotate only the group labels and forget the epsilon sign.

For each Taylor assignment, the coefficient of a native colour component is
exactly

```text
tr(As+1 ... Ak A1 ... As T_a) × (the remaining ordinary traces).
```

Here `T_a` is the already pinned native generator in position `a`. Summing the
finite Taylor alternation with its original signs gives six matrices. For
each lexicographic pair `(i,j)`, taking `tr(T_a × matrix)` for every `a=0,...,51`
gives the whole coefficient row of that second jet. This proves the identity
simultaneously for all `6×52=312` native odd coordinates. The argument is a
finite distributive identity over the integers. It introduces no denominator,
normalization, interpolation hypothesis, numerical rank or colour projector.

The implementation computes the matrix word before the odd letter only once.
All remaining factors are even. Its cache keys contain the entire ordered
group word and the exact unconsumed Taylor mask. They therefore identify
identical polynomial contractions, not merely equal values at a chosen point.

## All epsilon signs remain present

The unchanged `splits` function assigns all fourteen slots to the marked and
unmarked traces, with the sign of that slot shuffle. The unchanged `extensions`
function then removes both slots of the marked jet. It retains both possible
orders of the two distinct Taylor labels and the sign required to express the
second jet in lexicographic order. Finally the first-jet word recurrence
removes every remaining slot with its epsilon sign.

Thus every original Taylor summand appears exactly once, including those in
which the two slots of the second jet belong to the same epsilon column. A
repeated Taylor label in one exterior second jet vanishes in both evaluators.
The fixed `validate_recipe` phase retains the ordering of the original labelled
slots. Its contribution is not inferred from an evaluation.

## Source reconstruction and complete classical action

The source is linear in the six odd matrix inputs. Contracting the 312 native
coefficients with all 312 original first-odd-parameter components therefore
recovers its original scalar evaluation exactly. The classical action on a
first jet is zero. On the single second jet it is the existing commutator

```text
Q0 Yij = Xi Xj - Xj Xi.
```

For each of the six retained pairs, replace that second jet by this full
commutator inside the opened matrix trace and add the six results. This is the
entire classical action of this cochain, including all colour components. The
unique odd letter is the only factor on which the derivation acts. There is
no omitted derivative term and no homogeneous correction has been chosen.

The proof holds over the integers for the pinned integral generators and over
the rationals after scalar extension. The modular implementation uses only
finite polynomial operations and reduction. For its two primes, every product
of reduced 26-by-26 matrices is bounded by `26(p-1)^2` before reduction.
Native-colour contractions are bounded by `676 max|T_a[i,j]| (p-1)`. Both
integer bounds are checked before execution. Python integers handle scalar
accumulations. The fixed commutator subtraction is bounded by
`52(p-1)^2`, also strictly below the signed 64-bit maximum at both primes.

## Independent executable controls and limits

The scalar reference executes the previously published exterior-valued trace
product. It never imports the opened-gradient algorithm. Its only replaced
function loads the identical authenticated representation file from this
package's portable path. Its Taylor-sign helpers are shared and are explicitly
not claimed to be independent implementations.

The registered trial compares each gradient against the original generic
scalar source and full classical action. One complete set of 312 coordinate
unit inputs and another 56 coordinate inputs are evaluated by the original
scalar contraction, in addition to the eight source/action comparisons.
These controls test the executable signs, order and normalization; the finite
polynomial calculation above supplies the characteristic-zero identity.

All 312 colour coordinates are retained at each sampled first-jet assignment.
That does **not** prove that any finite list of assignments is injective on the
3720-dimensional polynomial space. Nor does it prove that the selected trace
recipes span that space. A future independent nonzero minor of order 3720
and the exact character dimension would prove a complete middle basis. The
complete predecessor spaces of dimensions 904 and 9103, terminal dimension
704, their full action and all finite-colour relations remain additional
L-C04 obligations. This control earns zero points.
