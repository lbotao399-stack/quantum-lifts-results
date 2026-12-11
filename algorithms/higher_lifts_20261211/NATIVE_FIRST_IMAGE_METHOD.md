# Native SO(19) first-image calculation

The input is the original source with `N=19,p=10,r=5`: the determinant-fifth
scalar contraction, all six separately marked single-ghost paths, and two
unmarked mixed-ghost paths. Its Pfaffian degree is 23 and its first-jet
relation has 25 letters. The primitive is the published tensor-natural
odd-trace reversal primitive. Its repeated-factor multiplicities and original
normalization are retained.

The complete target is the ordered quotient of weight `(6,6;4,4,4)`, with
59169 coordinates. The 56 finite-relation rows are tested on the complete
211-dimensional scalar flavour kernel, including all balanced dotted
components. The original source image has additional exact dotted
invariance, so it can be reconstructed from a complete simultaneous flavour
and dotted kernel. These two uses of the frame are separate: the dotted
equations do not discard any finite-relation row.

## Covariance of the complete source

The scalar determinant has character five under a scalar flavour change.
The product of the six odd markers has dotted determinant character three;
the two unmarked mixed paths add character two. Thus the source relation
has determinant characters `(5,5)`.

The local merge in the tensor-natural primitive is the inverse of the
native second-jet differential from its 12 second jets to the 12 independent
graded commutators. It therefore commutes with scalar and dotted changes.
The cyclic, reversal, and odd-factor sums depend only on lengths and
parities, so the entire primitive preserves those characters. The native
first quantum operation removes the scalar determinant tensor and adds
the dotted determinant tensor. The complete first image consequently has
characters `(4,6)` and is invariant under determinant-one scalar and dotted
changes. This is a property of the entire native operation, before any
coefficient is queried.

`dotted_frame.py` imposes every dotted raising equation on the already
complete exact flavour kernel. It stores a rational basis of that entire
kernel, then chooses independent ordinary coordinate rows and records the
inverse coordinate change. Every one of the 59169 coordinates remains
explicitly reconstructible. No averaged operator on the cochain space is
formed or applied.

The independent character check is

\[
27101-23905-23905+19117+17483-15832=59,
\qquad 211-59=152.
\]

The count 152 is a check on the exact joint kernel; it cannot replace the
full integer equations and their exact rational residuals.

## Exhaustive native contraction

For each coordinate in the exact injective frame, the executable enumerates
all noncommuting orthogonal trace representatives and every inverse parent
of the native first quantum operation. Every incoming word is retained in
the inventory. The twelve scalar/dotted renamings share repeated
evaluations only: all original parent contributions are restored with their
native signs. The scalar and dotted determinant degrees are both five, so
the permutation signs coincide with the odd-degree signs of the public
native orbit routine. Multiplying the source character by the quantum
character leaves character one, as in the already verified SO(11) routine.

Every nonzero accumulated contraction row stores its native parent, exact
source coefficient, and every target-coordinate weight. Negative signed
stabilizers give exact zero source coefficients. The final full vector is
reconstructed with the explicit joint-kernel columns. This is a complete
first-image calculation only after every frame coordinate has finished.

## An algebraic simplification for a future uniform proof

Only relation terms with one odd-length trace can contribute to the ordered
first image. The relation has odd total length, so every term has an odd
number of odd traces. The primitive shortens one odd trace to even length.
If at least three odd traces were originally present, an internal quantum
action leaves odd spectators. Joining its second-jet trace to one odd
spectator still leaves an odd trace. All such terms vanish in the full
ordered quotient. Thus the odd-factor average is one on every contributing
term. A possible uniform proof can work with one odd trace-log insertion
and the exponential of all even traces, retaining both internal splitting
and joins to every even spectator.

The resulting candidate formula in the original native normalization is

\[
Q_1h(R)
=\frac{r(r+1)(r+2)}2(2N-3p-3r-1)\,R_{54}
\]

in the complete ordered quotient. Here `R54` denotes the already numbered
single marked mixed-path row in the native 56-row list. The scalar factor
comes from the existing Cayley identity. The displayed full formula is
**not yet proved**: the native splitting and joining terms still require
a complete derivation or a complete fixed-case coefficient certificate.

At SO(19) its multiplier is

\[
\frac{5\cdot6\cdot7}{2}(38-30-15-1)
=105(-8)=-840.
\]

The first nine independently reconstructed native coordinates are exactly

\[
(-18900,75600,604800,-756000,-151200,151200,37800,-1512000,-3780000).
\]

Each agrees with `-840 R54`. The three-coordinate presentation on rows
`1,9,18` has coefficients `(1050,-420,-1260)`. These are candidates until
every injective coordinate is checked. They do not decide a fifth
differential, an incoming-order classification, or any progress gate.
