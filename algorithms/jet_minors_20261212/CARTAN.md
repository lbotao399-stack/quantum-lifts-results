# Exact Cartan restriction and highest weights for the SU(3) benchmark

The conventions are those of the pinned single-theta products.py and proper_factors.py. In cartan.hpp a jet on either of the first two diagonal entries has byte
$128\,\mathrm{colour}+16\,n_++2\,n_-+\mathrm{theta}$,
where the last bit is one for a scalar jet and zero for a ghost jet. Each sorted monomial starts in the low byte. No admitted jet is the undifferentiated ghost. No jet needs either dotted degree above seven. Odd repeats vanish and inserting an odd variable picks up a sign for every larger odd variable crossed.

## Complete list

A degree-two or degree-three factor is recorded by its length, the two binary ghost counts, the two derivative counts and the exterior derivative bit. The remaining letters are copies of the scalar. The undifferentiated trace has scalars first, then the plus and minus ghosts in this order. In the graded commutative restriction all terms of the normalized symmetrization agree. An exterior derivative on a scalar vanishes and on a ghost gives its scalar jet, with the sign determined by preceding ghosts. A factor with the exterior bit but no ghost vanishes identically. The two ordinary derivative counts are distributed among all slots. For $h$ increments of a slot initially of degree $a$, the jet factor from successive differentiations is $(a+h)!/a!$. The multinomial for $s$ total increments gives $s!/\prod h!$. Their product gives
$$
 s!\prod \binom{a+h}{h}.
$$
Here $a=0,1$ so the individual factors are one and $h+1$. Both axes are handled in this way. Products are enumerated in increasing factor order with equal factors allowed only for even parity. Charge conservation and the lower bound of one Taylor degree per letter are the only further cuts. The algorithm evaluates **all** these rows.

## Two coordinate systems for one map

In the delivered separating vectors, use the first two diagonal entries and the negative of their sum. Each monochromatic assignment has contribution $+1$ from one of the first two entries. Every assignment also has contribution $(-1)^{\mathrm{length}}$ from the third.

For faster exact rank evaluation alone, extend scalars by a primitive cube root $\omega$. Replace the three traceless entries by
$$
 (z+w,\ \omega z+\omega^2 w,\ \omega^2z+\omega w).
$$
The first two rows have determinant $\omega^2-\omega\ne0$. A trace with $k$ occurrences of one colour and $d-k$ of the other now has coefficient
$1+\omega^{2k-d}+\omega^{d-2k}$.
It is three when $2k-d$ is a multiple of three and zero otherwise. Removing the row factor three per trace changes neither rank nor the independence of rows. All rows in a linear combination used below have the same factor degrees $2,2,3$. The transformed rows are rational. Rank is unchanged by a field extension, as witnessed by minors in both directions. No floating-point evaluation or finite-field upper bound is used.

The sparse reducer eliminates by the two leading coefficients divided by their common divisor. It removes common content and checks every potentially large integer combination in signed 128-bit arithmetic before narrowing. The two inputs to a product are signed 64-bit integers of magnitude strictly below $2^{63}$, so even a difference of two such products is representable. An overflow aborts the run.

## Highest vectors

At dotted weight $(4,4)$, raising a bare minus ghost gives a plus ghost unless it repeats the plus ghost. Raising one of the ordinary minus derivatives changes it to a plus derivative with coefficient equal to the minus derivative count. The exterior derivation commutes with raising. Sort the factors with graded signs. Append the identity to this matrix of raised **recipes**, placing those columns last. The echelon rows beginning in the identity columns give the entire kernel. Indeed their number is the row count minus the original rank, and their trailing entries are independent by triangularity. Applying a relation to the graded polynomials is equivariant. Conversely the image of the recipe space is a finite-dimensional dotted-spin module in characteristic zero. Splitting into irreducibles shows every singlet of the image has a singlet preimage. In particular its dimension equals the weight-zero dimension minus the next weight dimension.

The solver selects independent relations in the sparse coordinates, evaluates those same relations in the original diagonal entries, and divides each resulting vector by its nonzero integer content. This is a basis choice for a span. No physical operator normalization changes. The ranks of the two complete weight spaces are 176 and 143, giving 33 vectors with 49686 nonzero coefficients in the original diagonal entries. A development check also raised each resulting polynomial directly on its jets and obtained zero on every monomial.
