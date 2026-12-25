# Exact diagonal calculation at the first two degrees

[First image](FIRST.md) · [Words and products](cartan.py) · [Rank](diagonal.py) · [Integer verification](verify.py)

This is a calculation on the two-dimensional Cartan of $SU(3)$ with the three-colour Weyl action. The only simple-block columns used are ordinary restrictions of translated quadratic traces and their products. No computation of a new simple-block spectrum or quantum kernel enters.

At the diagonal weights of [the first-image proof](FIRST.md) take $b=8,9$. Call a word active if it has at least $b+2$ letters other than the undotted first scalar. We first compute an auxiliary quotient of the **active** words. Use just the following relations.

1. Use every Weyl column within a fixed species list.
2. Use one product with prescribed leading monomial for each eligible row, as specified below.
3. Remove rows with the first scalar differentiated once in each direction on two separate letters of the same Cartan component. These are dot-symmetric.

All these columns are in $S_b$ from the first-image proof. They stay in the active space. The auxiliary quotient has dimension **ten** in both cases. The proof needs a spanning result and exact relations, and makes no lower-bound assertion for the quotient by larger spaces. At $b=8$ the remaining words reduce to active words by the same relations.

## Word order and quadratic products

Use the integer label $\mathbf1_{1}+2\mathbf1_{2}+4\mathbf1_{3}+8n_++32n_-$, with indicators of the three exterior slots. Thus increasing order within each component is fixed. The central component comes before the traceless one. A letter of even exterior degree is odd. Sort with the exterior sign and discard odd repeats. The letters on the diagonal are otherwise free.

Use the following lexicographic key for the combined sorted species word.

* Number of nonscalar letters, counting every letter except undotted $x_1$.
* Number of letters with both dots or with a dot and two exterior slots.
* Negative count of singletons $2,3,+,-$.
* Negative count of dotted singletons $+,-$.
* The sorted list of integer labels.

The key is multiplicative on nonzero products at fixed lengths. Start with all quadratic traces of two singleton letters, now allowing $1$ too. Apply subsets of the translations in the order $1,2,3,+,-$ through the dotted bounds. These are classical cycles by the [quadratic construction](../su3_collision_20261224/WALLS.md#what-needs-to-be-lifted). Eliminate over the rationals first by the integer words, then by the stated key taking the smallest term first. There are 97 normalized leading pairs. The full expansions in this normalization have integer coefficients.

For a sorted traceless word match its last letter to the first earlier one giving a leading pair with perfectly matchable complement. Recurse on the complement. The resulting product has that word as leading term with coefficient $1$ after a possible sign change. Retain its entire expansion, with the central monomial as spectator. Remainders have strictly larger key. This gives a triangular reduction with no cancellation of the specified leading term.

## Rank bound

Process lists in reverse key order. The value of a dual functional on a matched monomial is fixed by the already processed remainder. A dot-symmetric value must be zero, giving an extra equation if the row was also matched. Every other unmatched value is an unknown for this list.

Write the two coordinates of each letter as $t,a$ in the frame $t+a,t-a,-2t$. A doubled odd species contributes its determinant and one traceless slot. Use the [cyclic eigenvectors](../su3_lower_20261224/WALLS.md#weyl-matrices) $t\pm c a$, $c^2=-1/3$, on the other symmetric powers. For a degree $n$ with minus multiplicity $x$ the coefficient at traceless count $y$ is
$$
 c^y[z^y] (1+z)^{n-x}(1-z)^x.
$$
Retain total cyclic weight zero and one representative per complementary pair. Reflection averaging leaves the invariant rows unchanged. Include the exterior sorting sign. With $s$ traceless slots in the whole row, the row factor is $(-3)^{-s/2}$, up to a common nonzero factor for the fixed determinants. In particular the factor must be retained across lists when using the product remainders.

At each step row-reduce the transposed Weyl columns on the unknowns with the known contributions on the right. Carry the free coordinates forward and save all compatibility equations on earlier coordinates. Working modulo $1000003$ gives the following bounds.

| $b$ | Lists checked | Reflected rows | Unmatched nonsymmetric | Inactive among these | Free before compatibility | Compatibility rank |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 726 | 539128 | 97699 | 33863 | 12 | 2 |
| 9 | 413 active | 483149 | 93317 | 0 | 12 | 2 |

At $b=8$ every inactive diagonal block is of full row rank on the indicated unmatched rows. Product remainders there can enter the active part and are left free to do so. At $b=9$ only active lists are needed. The rows used in the elimination are rational, up to the cancelled common determinant factor, and their denominators are units at the prime. A nonzero minor therefore gives an upper bound of ten on each active quotient dimension over the rationals.

## Independent integer equations

Use the ten remaining coordinates to propose ten dual functionals $\lambda$. For each active word with $s$ traceless slots take the centered representative modulo the prime of $3^{b+1-s/2}\lambda$. Divide by that power to obtain a rational candidate. This recovery rule alone carries no equality assertion.

[The second calculation](verify.py) checks every required annihilation over the integers. Product equations preserve $s$, so the common multiplier cancels. For Weyl invariance use the actual three-cycle
$$
 R(t,a)=\big(-(t+a)/2,(3t-a)/2\big).
$$
On reflected inputs the two rotations pair equally with the reflected dual. For total symmetric degree $d$ across ordinary powers, the integer equation is the vanishing against the reflected rows of $2^d(1+2R)$ after clearing the dual denominator. The check tensors the individual integer coefficient matrices of $(-t-a)^{n-i}(3t-a)^i$. The doubled odd species have rotation determinant one. This calculation uses arbitrary precision integers and no cyclic eigenbasis.

| $b$ | Nonzero rows of ten functionals | Largest absolute centered entry | Product equations | Symmetric rows | Lists with nonzero values |
|---:|---:|---:|---:|---:|---:|
| 8 | 88213 | 2832 | 275918 | 7568 | 368 |
| 9 | 121683 | 5852 | 387234 | 10560 | 368 |

## Ten descendants

The entries in the table specify the input $P_i$ to the substitution $E_i$. The column $l$ counts **all** central letters. Pad that column with $1$ to length $l$ and the traceless column to length $22-l$ with $1$. Use increasing integer labels in each column. A superscript here denotes an ordinary power. The dot signs on a species denote the two derivatives.

| $i$ | $E_i$ | $l$ | Central | Traceless |
|---:|---|---:|---|---|
| 1 | $3\to+$ | 10 | $12,\ 3,\ 13,\ 23$ | $12,\ 13,\ 23,\ 123^3,\ 1-$ |
| 2 | $3\to-$ | 10 | $12,\ 3,\ 13,\ 23$ | $12,\ 13,\ 23,\ 123^3,\ 1+$ |
| 3 | $2\to+$ | 10 | $2,\ 12,\ 13,\ 23$ | $12,\ 13,\ 23,\ 123^3,\ 1-$ |
| 4 | $2\to-$ | 10 | $2,\ 12,\ 13,\ 23$ | $12,\ 13,\ 23,\ 123^3,\ 1+$ |
| 5 | $2\to3$ | 10 | $2^2,\ 12,\ 13,\ 1-$ | $12,\ 13,\ 23,\ 123^3,\ 1+$ |
| 6 | $1\to2$ | 10 | $12,\ 3,\ 13,\ 1-$ | $12,\ 13,\ 23,\ 123^3,\ 1+$ |
| 7 | $1\to3$ | 10 | $2,\ 12,\ 13,\ 1-$ | $12,\ 13,\ 23,\ 123^3,\ 1+$ |
| 8 | $1\to2$ | 18 | $12,\ 3,\ 13,\ 123^3,\ 1+$ | $12,\ 13,\ 23,\ 1-$ |
| 9 | $1\to3$ | 10 | $12,\ 13,\ 23$ | $12,\ 13,\ 23,\ 123^2,\ 12+,\ 1-$ |
| 10 | $1\to3$ | 10 | $12,\ 13,\ 23$ | $12,\ 13,\ 23,\ 123^2,\ 1+,\ 12-$ |

Write $X_i=E_iP_i$. At $b=8$ pair the $X_i$ with the ten duals and at $b=9$ pair the $D_3X_i$ with the corresponding ten duals, in rows. Use the cleared integer duals, divided by $3^{b+1}$, so the entries are precisely the proposed rational values. Denote these matrices by $A_8,A_9$ locally. The checks give
$$
 \det A_8=560/9,\qquad A_9=6 A_8,\qquad \det A_9=3762339840 .
$$
All these words, and the correction words $(E_iD_3)P_i$, are active. Nonvanishing and the upper bound prove each displayed list is a basis in its auxiliary quotient. Form $R_9$ by evaluating the correction words on the second set of duals. Their coordinates are therefore exactly $M=R_9 A_9^{-1}$. The resulting relations also hold after passage to the larger relation spaces $S_b$.

The polynomial identity
$$
 210\det(A_9+rR_9)=(r+5)(r+6)(r+7)\det A_9
$$
is verified over the rationals at $r=0,1,\ldots,10$. Both sides have degree at most ten. This proves the determinant for every excitation, including all terms in which a lowering differentiates the transporting factor.
