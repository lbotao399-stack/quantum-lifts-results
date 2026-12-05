# Sparse elimination in the complete native discovery maps

## Mathematical input and scope

The input is the entire integer matrix of a published native formal
differential, with the repository's original source indices and canonical
target words. A row is one complete differential image. No colour,
derivative, trace partition, source vector, or homogeneous freedom is
discarded. The only field operation introduced by the numerical backend is
reduction of that integer matrix modulo a certified prime.

The implementation is generic integer linear algebra. It does not choose a
candidate state, reconstruct a missing scientific input, infer a quantum
lift, or certify a complete discovery region. The accompanying production
controls use complete already-published Sp3 and Sp4 maps. They are not new
fortuitous classes or new gauge-family scans.

## Exact elimination and certificate

First, connect two source rows whenever their images share a nonzero target
coordinate. Distinct connected components have disjoint column supports.
Reordering rows and columns therefore gives a block diagonal matrix; no
entry is lost. The original native indices are carried through every step.

Inside a component, choose a nonzero entry. Put its current row and column
first for the following calculation. Write the current matrix as

\[
\begin{pmatrix}v&b\\c&D\end{pmatrix},\qquad v\ne0.
\]

Here `v` is that entry, `b` its other row entries, `c` its other column
entries, and `D` the remaining submatrix. These are matrix-block labels,
not new physical operators or normalizations. Subtract `c_i/v` times the
first row from every remaining row. Each remaining entry is explicitly

\[
D_{ij}-c_i v^{-1}b_j.
\]

The resulting matrix and identities are

\[
\begin{pmatrix}1&0\\-c/v&I\end{pmatrix}
\begin{pmatrix}v&b\\c&D\end{pmatrix}
=
\begin{pmatrix}v&b\\0&D-cb/v\end{pmatrix},
\]

\[
\operatorname{rank}
\begin{pmatrix}v&b\\c&D\end{pmatrix}
=1+\operatorname{rank}(D-cb/v).
\]

Every selected row and column is appended to the certificate in pivot
order. For any later selected square minor, apply the same row subtraction
to that original selected minor. The row-subtraction matrix has determinant
one. Expansion along its first column gives `v` times the selected minor of
the Schur complement. Induction proves

\[
\det(\text{original selected minor})
=\left(\prod\text{recorded nonzero pivots}\right)
 \det(\text{selected final-core minor}).
\]

There is no unrecorded permutation sign: both lists defining the selected
minor use the recorded pivot order, followed by the core's recorded order.
The independent checker forms this original-coordinate minor directly and
computes its determinant with FLINT, without replaying Schur elimination.

The chosen pivot heuristic first minimizes the current row support, then
the support of a column within that row. Ties use the original integer
indices. This heuristic affects cost and the particular nonzero minor,
never the rank identity. Sparse dictionaries store every nonzero remainder.
An optional update-work limit stops before a pivot and passes the entire
remaining Schur matrix to the existing dense FLINT routine. This fallback
also satisfies the displayed identities; it does not select a smaller
scientific subspace.

## Direct rational rank, without an acyclicity assumption

The separate `exact_rank.py` / `exact_schur.cpp` backend replaces field
residues by arbitrary-precision GMP integers. It uses the same complete
support decomposition and pivot heuristic. It does not use the modular
rank, a known answer, a character dimension, or nilpotence as an upper
bound.

For a pivot row with entry `v` and another row with entry `a` in the pivot
column, form every coefficient of

\[
v\,\text{other row}-a\,\text{pivot row}.
\]

The pivot-column coefficient is exactly `v a-a v=0`. Divide the remaining
integer coefficients by their positive common gcd. The division is exact
coefficient by coefficient. Multiplication by the nonzero pivot, subtraction
of a multiple of another row, and division by the nonzero gcd are invertible
row operations over the rationals. A row that becomes identically zero is
therefore a proved dependence, rather than a modular zero.

The backend separately tracks each row's rational scale relative to ordinary
Gaussian elimination. Initially this scale is the reciprocal of its removed
gcd. An elimination with pivot `v` and removed gcd `g` multiplies the scale
of the other row by `v/g`. If its recorded pivot is `v` and its scale is `s`,
its pivot in ordinary Gaussian elimination is exactly `v/s`. Consequently

\[
\det(\text{original selected minor})=\prod\frac{v}{s}.
\]

The product is computed as an exact GMP rational and is required to have
denominator one. The resulting nonzero integer and the original selected
rows and columns are exported. FLINT independently rebuilds each selected
original-coordinate minor and checks its determinant modulo a separate
verification modulus. This check never treats a modular zero as a rational
zero: the rational rank upper bound comes from the exhaustive GMP elimination.

On successful completion every support component has a literally zero
residual. Every original row lies in the rational span of the selected
original rows, while the nonzero integer minor proves their independence.
This proves both bounds on the rational rank. It remains valid when the
stable complex has nonzero cohomology. The optional coefficient-bit guard
returns `completed: false` and only a rank lower bound if it stops early;
such an interrupted run cannot be mistaken for an exact rank.

The Python input currently accepts integer source coefficients within the
native signed-int64 sparse-input contract. All arithmetic after input uses
arbitrary-precision GMP. Rational input rows must first be cleared exactly
by the caller; silently truncating rational coefficients is rejected. Sorting
CSR indices changes only storage order and never a native coefficient.

## Existing rational upper bounds for the modular controls

A nonzero determinant modulo `p` proves that the corresponding integer
determinant is nonzero over the rationals. Thus each reported rank is a
rational lower bound. A zero modular remainder alone is never a rational
upper bound.

For the complete Sp3 maps, the existing independent literal differential
and nilpotence certificates supply the upper bound at the full middle
dimension 2870. The independently checked lower ranks satisfy

\[
1672+1198=2870.
\]

Both ranks are therefore exact over the rationals. For the complete Sp4
maps, the existing complete middle dimension and literal nilpotence give

\[
6940+4687=11627.
\]

These two ranks are likewise exact. The next rank equals its complete target
dimension,

\[
937=\dim C_{13},
\]

so it is also exact. The target cohomology remains

\[
5699-4687-937=75.
\]

These upper proofs are the pinned published native certificates, not newly
inferred from modular zeros. They provide an additional comparison for the
modular backend. The new exact backend also computes these rational ranks
directly, without these upper proofs. The old finite-rank quotient and
quantum claims are unchanged.

## Resources and limitations

For a sparse pivot whose current row and column have respectively `r` and
`c` nonzero entries, the backend performs `(r-1)(c-1)` Schur update attempts.
The receipt sums this exact count and records the largest number of stored
sparse entries, including transient fill before the pivot row is deleted.
All modular products fit in unsigned 64-bit arithmetic because
`2 <= p <= 2^31-1`. The Python interface rejects noninteger coefficients,
composite moduli, negative work caps, and unsafe duplicate-entry sums.

Sparse elimination has no universal low-fill guarantee. Dense problems can
still require a large dense core. The complete native controls eliminate
without such a core; the receipts record this observed fact rather than
assuming it for future charges. A matrix-stage speedup does not imply the
same factor for input generation, finite-character calculations, finite
identity construction, the quotient, or a complete discovery run.
