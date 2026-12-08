# Complete adjoint matrices in the existing native basis

The indices of the 52 generators are exactly those in the pinned
`f4_resume_20261204/native26.json.gz`. The generator matrices and their
normalization are not changed. The data packet constructs the full action of
each generator on all 52 original generators.

For each ordered pair of original generators, `build.py` forms the literal
26-by-26 commutator. It selects an invertible 52-by-52 submatrix of the original
52 flattened generators, solves for its native coefficients over the rational
numbers, and reconstructs **all 676 entries** of the commutator. The stored
adjoint matrix for generator index `a` has those coefficients in column `b`;
row `c` is the coefficient of the original generator with index `c`.
Every rational coefficient is stored as its numerator and positive denominator.
No finite-field fit is used to derive the representation.

The selected nonzero determinant proves that native coefficients are unique.
Matrix associativity then gives, on every native generator,

\[
[T_a,[T_b,T_c]]-[T_b,[T_a,T_c]]=[[T_a,T_b],T_c].
\]

Consequently the 52-by-52 matrices satisfy precisely the same commutator
relations as the original 26-by-26 matrices. This is the entire adjoint
representation. It neither selects a colour component nor replaces the
native invariant space by a subspace.

The stored invariant form is the original, unscaled
\(\operatorname{Tr}_{26}(T_aT_b)\). Cyclicity gives

\[
\operatorname{Tr}_{26}([T_a,T_b]T_c)
+\operatorname{Tr}_{26}(T_b[T_a,T_c])
=\operatorname{Tr}_{26}(T_aT_bT_c-T_bT_cT_a)=0.
\]

Its exact nonzero determinant and the complete matrix identity are checked.
The resulting adjoint matrices are skew with respect to this form, so cyclic
trace identities and reversal with sign \((-1)^m\) for a word of length \(m\)
remain valid. The original Taylor labels, epsilon signs, and cochain
normalizations remain unchanged when this full representation is used.
An adjoint trace is a new allowed literal invariant; it is not identified with
a defining-representation trace or divided by a trace-index ratio.

`verify.py` imports no construction functions. It uses dense row arithmetic
with integers and the stored common denominator to check every original
26-by-26 commutator, every 52-by-52 adjoint commutator, the full trace form,
all its invariance identities, and tracelessness. For stored adjoint numerator
matrices with common denominator, both sides of the adjoint commutator
identity have the same squared denominator; the checker compares their
integer numerators directly.

This packet supplies native representation input only. It does not claim a
complete trace family, a character-complete cochain basis, an action matrix
on that basis, or any score increment. Any later production bank must have
its own frozen recipes, frame, resource bounds, independent validation and
actual rank certificate.
