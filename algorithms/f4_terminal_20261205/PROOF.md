# Full-cubic terminal opening and exact native derivatives

The mathematical cochains are exactly the four-cubic graphs in the frozen
`f4_native_checkpoint_20261204/albert_bank/PROOF.md` and its literal candidate
bank. This continuation changes no tensor, coefficient, epsilon convention,
normalization, or native colour basis. The full metric is inverted; no colour
projector or irreducible colour decomposition is constructed.

## The forward contraction

Construct the full lower four-index tensor by contracting the third index of
two unmodified cubics with the original inverse metric. Independently raise all
four free indices with that inverse metric to obtain the upper tensor. The
left half acts on the lower tensor by transposed native operators. The right
half acts on the upper tensor by native operators. In both halves form the
commutator before applying the transpose or tensor-axis operation.

For each half the twelve signed epsilon-four terms apply the commutator and
the remaining two first jets to the three prescribed end axes. The six signed
epsilon-three terms then apply the three prescribed first jets in chronological
order to the middle axes. These are full sums, including repeated middle axes.
The left index at position r contracts with the right index at the recorded
join[r]. In NumPy's index convention, the right tensor is therefore transposed
by `join` before the full 26^4-entry scalar contraction.

The frozen bank supplies the polynomial highest-weight proof and exact
one-second-jet preimage. All four cubic vertices and six metric edges retain
coefficient one. In particular the cubic metadata 28/3 is never divided out.

## Reverse differentiation retains every occurrence

For an axis operation, write its array entries without changing the physical
notation: each output entry is the sum over the old axis index of the matrix
entry times the old tensor entry. Differentiating this finite polynomial sum
has two contributions. The derivative with respect to the old tensor applies
the transpose matrix to the output covector. The derivative with respect to
the matrix contracts that output covector with the old tensor over the other
three indices. `Tape.backward` implements these two full contractions. For a
signed sum it passes the covector to every summand with its exact sign.

The contraction of the two final halves gives the complete right tensor as
the left covector, and the inversely permuted left tensor as the right
covector. Every forward node is then visited in reverse order. Shared nodes
sum all incoming covectors before they are differentiated. Thus no first-jet
occurrence is omitted and no particular native colour is selected.

Undo the left transpose on its matrix covectors. For each formed native
commutator the four terms are

\[
\delta(X_iX_j-X_jX_i)
 =\delta X_iX_j+X_i\delta X_j
  -\delta X_jX_i-X_j\delta X_i.
\]

The code distributes its complete matrix covector through all four terms and
adds the direct first-jet covectors from both halves. Contracting those four
26-by-26 covectors with every one of the original 52 native matrices gives
all 208 derivative coordinates. Five original evaluation assignments give
all 1040 recorded coordinates. These are formal derivatives over the finite
field, not derivatives of floating-point remainder as a real function.

The left half is linear in its one commutator occurrence. Its six commutator
covectors are therefore also the six open coefficients obtained by replacing
that occurrence with the original odd second jet. Contracting every one with
all 52 native matrices gives all 312 source coefficients at a point, or 1560
at five points. Inserting the six original commutators gives exactly the
terminal scalar. This implements the frozen free-word Q0 identity without
changing its coefficient. All source coefficients are retained even when the
terminal candidate is dependent.

## Exact arithmetic and characteristic-zero inference

Binary64 is only a container for exact integer residues. The allowed primes
are 1009 and 1013. All stored residues lie between zero and prime minus one.
An axis contraction has 26 summands, an open matrix contraction has 26^3
summands, and a full scalar contraction has 26^4 summands. Hence the largest
unreduced dot product is bounded by

\[
26^4(1013-1)^2=468009228544<2^{53}.
\]

All products and all partial sums are integer-valued and exactly representable.
Signed sums and commutator products obey smaller bounds. The quotient used
only for residue reduction has magnitude below 2^29; its binary64 rounding
error is less than 2^-24, whereas the distance of a nonintegral quotient from
an integer is at least 1/1013. Floor therefore gives the exact integer quotient.
This is exact modular tensor arithmetic. Matrix rank is computed separately
by FLINT finite-field elimination and checked by ordinary int64 matrix
multiplication, never floating-point rank or a tolerance.

The metric determinant is the previously independently certified integer 3.
The graph coefficients lie in the rationals with denominators supported only
at 3. Both primes are invertible on those denominators. Every selected row is
an actual rational invariant polynomial in the unchanged native colour
coordinates. A nonzero evaluation minor modulo the prime therefore proves
that its determinant over the rationals is nonzero, and proves independence
of the corresponding native cochains in characteristic zero.

The 543 starting rows and all their independent native replay data are the
immutable preceding certificate. The complete archived data are authenticated
before reuse. Each new row is reduced against those 543 rows using their saved
exact minor, then against all previously retained new rows. The final square
minor is extracted from the actual original rows and actual native derivative
positions, and both products with its inverse are checked entry by entry.
All attempted rows, including dependencies, are retained and reconstructed
from the selected sampled rows by the separate checker.

A rank below 704 is only a polynomial independence lower bound. It proves
neither that this finite candidate bank spans the terminal space nor that the
sampled frame is injective on the entire space. Even complete terminal rank
704 would leave the other native spaces and complete action obligations of
L-C04 open. This continuation claims no Pro-budget discovery or benchmark
speedup, and changes no scoring condition.
