# Direct adjoint integrals and cancellations in the index

[Question](../INDEX_TEST.md) · [Use at finite coupling](README.md) · [Weyl integral](trace.py) · [Comparison](compare.py) · [All 57 tests](results.txt)

The index weights are the three doubled charges $2R_i+2J_L$ and the doubled magnetic right spin $2J_R$. The level $j$ is the sum of the first three. At a fixed weight sum the state multiplicities at every $e=2J_L$ with spin-statistics sign $(-1)^{e+2J_R}$. Compare with the gauge integral of the free-letter supertrace. The comparison includes the vacuum. For the two unitary groups we also retain charge conjugation $C$ acting by negative transpose on each adjoint.

| Theory | Through $j$ | Weights with states | Nonzero index | States | Sum of absolute coefficients | Opposite-sign cancellations | Outside marked |
|---|---:|---:|---:|---:|---:|---:|---:|
| $SO(7),Sp(3)$ | 30 | 4,342 | 4,336 | 20,623,082 | 3,348,618 | 8,637,232 | 870 |
| $SO(9),Sp(4)$ | 34 | 6,833 | 6,827 | 198,308,979 | 22,660,677 | 87,824,151 | 2,645 |
| $SU(3),C=+1$ | 36 | 8,419 | 8,416 | 124,508,911 | 12,232,849 | 56,138,031 | 4,472 |
| $SU(3),C=-1$ | 36 | 8,346 | 8,345 | 123,769,120 | 12,521,170 | 55,623,975 | 9,267 |
| $SU(4),C=+1$ | 28 | 3,391 | 3,385 | 9,191,768 | 1,765,354 | 3,713,207 | 0 |
| $SU(4),C=-1$ | 28 | 3,336 | 3,336 | 8,900,511 | 1,754,649 | 3,572,931 | 6 |

The number of cancellations is half of the difference of the preceding two columns. These are cancellations **among the survivors**. In particular at signed rank four the 136,563 actual first pairs of the orthogonal theory have already disappeared. At the 6,882 [kinematically allowed weights](../level34/CHECKS.md#checks-and-inputs), 49 are empty and six more have zero index. At $SU(3)$ forgetting $C$ leaves just 694,323 in the absolute sum. The outside counts use separate product calculations. The index alone does not give them.

## Free integral

Write $x_i$ for the scalar monomial of weight two on axis $i$, $y_\pm$ for weight one on each axis with last entry $\pm1$. Thus $y_+y_-=x_1x_2x_3$. The on-shell single letter index is
$$
 1-\frac{(1-x_1)(1-x_2)(1-x_3)}{(1-y_+)(1-y_-)} .
$$
The numerator over the common denominator consists of three scalars, three negative scalar pairs, $-y_+-y_-$ and $2y_+y_-$. This implements the vector equation and the two derivative towers. For each cycle of length $k$ take the $k$th powers of **the monomials** with the original supertrace signs. Multiply by the character of the $k$th power of the colour action. For a cycle list with $m_k$ cycles of length $k$ divide by
$$
 \prod_{\substack{k\ge1\\\text{cycle lengths}}} k^{m_k}m_k! .
$$
Enumerate all lists of total length at most the level cutoff divided by two, since a scalar has level two. Clear a common factorial before any addition and check divisibility after summing.

[trace.py](trace.py) computes the colour integral without a cohomology table. Start a Weyl alternant at half the sum of positive roots. Multiply by each cycle character by shifting by all its weights, folding back with the determinant sign and discarding singular terms. For the special unitary algebra in $n$ colours the zero multiplicity is $n-1$, and the roots are differences of two distinct coordinate weights. For the signed groups of rank $r$ use $r$ zeros and both signs on each pair of distinct coordinates, together with positive and negative single coordinates of size one for $B_r$ and two for $C_r$. The cycle multiplies weights by $k$. Split the cycle list in two. Orthogonality gives the ordinary dot product of the expanded coefficients since these class functions are real. A second splitting checks all lists of total length at most twelve.

## Charge conjugation

In the second integral insert the diagram involution, represented using an antidiagonal symmetric form in odd dimension and an alternating form in even dimension. It differs from negative transpose by inner conjugation. On the fixed torus use eigenvalues $t_i,t_i^{-1}$ with a middle $1$ when $n$ is odd. Put $z_i=t_i^2$, and write $r=\lfloor n/2\rfloor$ here. There are $r$ fixed positive Cartan eigenvalues and $n-1-r$ negative ones. The root spaces give the following cycle terms in addition to $r+(-1)^k(n-1-r)$.

* On a fixed root the eigenvalue is $(-1)^n z_i^{\pm1}$, raised to power $k$.
* The remaining roots occur in exchanged pairs. For distinct $i<l$ the contribution for each choice of signs is $2(z_i^{\pm1}z_l^{\pm1})^{k/2}$ for even $k$ and zero for odd $k$. In odd dimension include also $2z_i^{\pm k/2}$ for even $k$.

Indeed the determinant of one minus the involution times the torus on such a pair gives a factor with the squared monomial. At odd $n$ the pair on the middle coordinate combines with the negative fixed root to give $(1-z_i^{\pm1})(1+z_i^{\pm1})=1-z_i^{\pm2}$. At even $n$ the positive fixed root gives $1-z_i^{\pm1}$. The folded Weyl measures in the $z_i$ are therefore $C_r$ and $B_r$ respectively, normalized by the vacuum. Take the half-sum and half-difference with the untwisted integral and require integral coefficients in both.

## Independent charge tests

[compare.py](compare.py) uses the [rank-three](../../so7_window_20261221/level30/data/physical.csv.gz) and [rank-four](../level34/CHECKS.md#tables) tables only after computing the two signed integrals. It checks equality of both integrals and then exact equality with the survivor sum as dictionaries of weights. For the [three-colour](../../su3_window_20261221/level36/data/physical-su3.csv.gz) and [four-colour](../../su4_window_20261221/data/physical-su4.csv.gz) tables use the state dimensions at each spin and sign. Collect the [outside rows](../../su_quantum_20261221/README.md) in the same coordinates. At three colours a row with dotted orders $u,v$, flavour counts $i,k,l$ and length $Y$ has doubled conserved charges $(2i+u+v,2k+u+v,2l+u+v,u-v)$ and $e=i+k+l+u+v-Y$. At four colours expand the [negative sextet](../../su_quantum_20261221/FIRST.md).

For [each finite subgroup](../finite/README.md) average the index on the exponent $R_1-R_2$ with the two other rotations of the flavour axes related by symmetry. Compare it with the alternating sum of the [projected spin rows](../finite/data/charges.csv.gz) after expanding all right spins. The resulting index uses $j,2J_R$ only. In the octahedral example 165 of 167 occupied weights have nonzero index. The absolute sum is 766,981 among 8,281,079 states.

## Adjacent left spins

Subtract Weyl images on the three flavour axes and the right spin before counting cancellations. This gives a stronger absolute bound. Multiply each compact coefficient by its representation dimension. At rank four this gives 51,052,497 and leaves 73,628,241 opposite-sign cancellations. To test how many could even be disjoint adjacent pairs with the observed multiplicities, start at the lowest spin and use as many of the next grade as possible. Matching a lowest vertex to an unused neighbour adds a pair. If its neighbour was already paired to a higher vertex, exchange the two choices with no loss. Induction proves maximality. This is a combinatorial bound, independent of the Ward identities and of any constraints on short supermultiplets.

Exactly one cancellation is lost on imposing adjacency, both at signed rank three and four and in the positive $SU(4)$ sector. It is the same compact singlet,
$$
 j=12,\quad (2R_i+2J_L)=(4,4,4),\quad J_R=0,\qquad
 (h_0,h_1,h_2,h_3)=(2,1,0,1).
$$
Here $h_e$ is the multiplicity at grade $e$. The index is $2-1+0-1=0$. The grade-three state has no grade-two neighbour and one grade-zero state is left as well. This is one reason to impose the [directional condition](README.md#local-proof) when testing a proposed extra set of shortening pairs.

Run `python3 -BSu compare.py | diff - results.txt` here with Python 3.11 or later. In the receipt `rows` and `compact_rows` keep the left grade, `labels` and `compact_labels` forget it, and `support` counts the nonzero magnetic index. The intervening `nonadjacent` lines give the compact label followed by the multiplicities starting at grade zero.
