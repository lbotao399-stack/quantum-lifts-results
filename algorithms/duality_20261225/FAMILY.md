# All spins at level $4r+12$

[First two maps](../so_sp_magnetic_20261223/FIRST.md) · [Last map](TERMINAL.md) · [Common kernel](KERNEL.md) · [Physical assumptions](PHYSICAL.md) · [3,792 rows](spins.csv)

Take $SO(2r+1)$ and $Sp(r)=USp(2r)$ in the [ordered relative theory](../n4_d2_20261219/WARD.md). The level is $j=2(E+J_L)$, with energy $E$ and magnetic spins $J_L,J_R$. Fix the three conserved internal weights and the right weight,
$$
 (R_1+J_L,R_2+J_L,R_3+J_L;J_R)=(2r-1,4,3;0).
$$
On the orthogonal side at rank $r\ge5$ the first differential has the following ranks. Over each arrow is its rank, and the entries are $e=2J_L$.
$$
 3\xrightarrow{5}2\xrightarrow{10}1\xrightarrow{10}0 .
$$
All other state ranks vanish, including all symplectic ranks. On the symplectic side one product direction enters at first order at $e=2$. After that division all survivors at both ends are products. The [full relations among the recipes](KERNEL.md) agree over Laurent series.

The [earlier calculation](../so_sp_magnetic_20261223/README.md) fixed the middle and its two adjacent maps. The fifth ordinary polarization in [the terminal calculation](TERMINAL.md) gives the last two independent columns needed for the third map. The [exact identity table](../so_sp_magnetic_20261223/RANKS.md) bounds every other source. On the orthogonal side every survivor now has a closed marked lift. On the symplectic side the only missing lift has the [nonzero first product remainder](../sp_product_family_20261221/CONTACTS.md). A closed lift divisible by the loop parameter in cochains after subtracting a boundary gives a closed lift of its remainder. This excludes every further differential.

## Numbers at a magnetic weight

Subtract the following numbers from the universal trace dimensions at the corresponding spins. This gives the common final dimension. At $e=4,5,6,7$ subtract zero.

| Rank | $e=0$ | $e=1$ | $e=2$ | $e=3$ |
|---:|---:|---:|---:|---:|
| 3 | 298 | 1,008 | 352 | 78 |
| 4 | 460 | 1,349 | 425 | 84 |
| 5 | 536 | 1,457 | 444 | 84 |
| 6 | 560 | 1,474 | 447 | 84 |
| 7 | 566 | 1,475 | 447 | 84 |
| $r\ge8$ | 567 | 1,475 | 447 | 84 |

At rank three the three ranks in descending spin order are $5,5,0$. At four they are $5,9,7$. The two lower-rank inputs are the full [three-plane](../so7_sp3_window_20261221/README.md) and [four-plane](../so9_sp4_window_20261221/README.md) windows.

For example at rank six the columns below use vector dimensions, with both members of every pair counted in the classical space.

| $e$ | Universal | $SO(13)$ classical | Incoming | Outgoing | $Sp(6)$ classical and both final spaces |
|---:|---:|---:|---:|---:|---:|
| 0 | 7,504 | 6,954 | 10 | 0 | 6,944 |
| 1 | 51,861 | 50,407 | 10 | 10 | 50,387 |
| 2 | 74,444 | 74,012 | 5 | 10 | 73,997 |
| 3 | 96,266 | 96,187 | 0 | 5 | 96,182 |
| 4 | 66,755 | 66,755 | 0 | 0 | 66,755 |
| 5 | 21,014 | 21,014 | 0 | 0 | 21,014 |
| 6 | 6,301 | 6,301 | 0 | 0 | 6,301 |
| 7 | 398 | 398 | 0 | 0 | 398 |

## Compact multiplicities

Let $s$ be the common count of either dotted label. The flavour-first Taylor weights and number $Y$ of letters are
$$
 (2r-1-s,4-s,3-s;s,s),\qquad
 Y=2r+6-s-e,\qquad 0\le s\le3 .
$$
No letter contains two copies of the first flavour, so $e\le7$. Each excess, dotted count, length and transposed Taylor diagram has an independent classical multiplicity. Apply the [exact sequence and rank induction](../so_sp_magnetic_20261223/RANKS.md#from-finite-identities-to-the-physical-spaces) before summing. In particular the classical loss is the rank of the map from identity cohomology to universal cohomology at length $Y$, and the extra classes come from its kernel at $Y+1$.

Write $(a,b,c)$ for a dominant triple of conserved weights and $k$ for a nonnegative integral right spin weight. The complete list of possible compact highest labels contributing here is
$$
 a=2r+6-b-c,\qquad a\ge b\ge c\ge0,\qquad b+c\le7,\qquad 0\le k\le c .
$$
Indeed the top must dominate the chosen weight. Conversely these inequalities give $a\ge2r-1$ and $c\le3$, precisely the two dominance tests, and every indicated integer spin contains zero. The bound on $k$ follows from $k\le s\le c$ at the top. Thus every diagram needed at any of these dominant magnetic weights occurs already in the original census. This argument works at each $s$ separately, since compact rotations preserve $s$.

There are 40 possible dominant charge choices for $r\ge4$ and 37 at three. At each take
$$
 (a-s,b-s,c-s;s+k,s-k),\qquad k\le s\le c .
$$
Use ordinary weight multiplicities for the transposed diagram with two odd labels. For compact highest multiplicities apply the three-row Weyl alternation and subtract the value at $k+1$ from that at $k$. [family.py](family.py) checks the inverse at every row. In the restriction to a magnetic triple $(x,y,z)$ count all interlacing pairs of integers $i,l$ with
$$
 a\ge i\ge b\ge l\ge c,\qquad i\ge x\ge l,\qquad i+l=x+y
$$
and right weight between $-k$ and $k$. The [stabilization of the identity complexes](../so_sp_magnetic_20261223/RANKS.md#why-the-finite-test-suffices) and the insertion of two first-flavour slots beyond the lower rows prove that the finite test suffices. The universal count still grows with rank.

For $r\ge5$ the nonzero first ranks on **highest copies** are as follows. In each row the three rank columns start at $e=3,2,1$ respectively.

| $b,c$ | $k$ | $3\to2$ | $2\to1$ | $1\to0$ |
|---|---:|---:|---:|---:|
| 3,3 | 0 | 0 | 2 | 0 |
| 3,3 | 1 | 0 | 0 | 1 |
| 4,2 | 0 | 0 | 0 | 1 |
| 4,3 | 0 | 2 | 6 | 3 |
| 4,3 | 1 | 2 | 2 | 3 |
| 5,2 | 0 | 1 | 0 | 1 |

The symplectic gain is one highest copy at $(a,b,c;k)=(2r,3,3;0)$, $e=2$. Its magnetic contributions to $(b,c;k)=(3,3;0),(4,3;0)$ describe one compact module. Weight each highest copy by
$$
 \frac{(a-b+1)(a-c+2)(b-c+1)(2k+1)}{2}.
$$
Adding the eleven nonzero ranks with these dimensions gives $160r^2-456r+281$ orthogonal pairs. The symplectic gain has dimension $(r-1)(2r-1)$.

| Rank | Universal | Orthogonal classical | Pairs | Both final | Symplectic gain |
|---:|---:|---:|---:|---:|---:|
| 3 | 435,948 | 379,485 | 148 | 379,189 | 10 |
| 4 | 3,232,830 | 3,093,261 | 855 | 3,091,551 | 21 |
| 5 | 17,121,864 | 16,859,469 | 2,001 | 16,855,467 | 36 |
| 6 | 69,268,689 | 68,855,301 | 3,305 | 68,848,691 | 55 |
| 7 | 231,301,365 | 230,709,240 | 4,929 | 230,699,382 | 78 |
| 8 | 670,598,619 | 669,797,538 | 6,873 | 669,783,792 | 105 |

These totals include all weights of the selected compact modules. Other compact highest weights at the same level are outside the test.

## Universal count

For every even length $Y\ge2$ take the [single hook](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations) $(Y,1^e)$. If a weight has $h$ occupied labels and dotted counts $p,q$, its multiplicity is
$$
 \binom{h-1}{e-\max(p-1,0)-\max(q-1,0)} .
$$
A coefficient outside the binomial range is zero. The first active label occupies the corner. Repetitions of an odd label beyond its first occurrence must enter the column. For each other active label one further copy can enter the column. A weight monomial $z$ of multiplicity $m$ contributes $(1-z)^{-m}$ for even total flavour count and $(1+z)^m$ for odd total flavour count. Retain the excess as a separate exponent.

[series.py](series.py) evaluates the coefficient for arbitrary first-flavour degree. Use $x$ for the first-flavour variable. The pure first-flavour part contributes the ordinary partition series in $x^2$. At each nonzero transverse weight the hook count is constant for positive first-flavour multiplicity at a fixed excess, subject to even length at least two. Separate the term at zero. The positive sequence is geometric with ratio $x^2$.

For transverse degree $w$ multiply the remaining coefficient by
$$
 \prod_{\substack{1\le i\le w\\\mathrm{transverse\ degrees}}}(1-x^{2i}) .
$$
This leaves a polynomial. Indeed, take the logarithmic derivative in total transverse degree. A term of degree $h'>0$ taken at its $j'$th multiple uses $1-x^{2j'}$ and leaves degree $w-j'h'$. Among the consecutive indices from $w-j'h'+1$ through $w$ at least one is a multiple of $j'$. This cancels the extra denominator. Divide the recurrence by $w$. The implementation checks each polynomial division.

For the desired magnetic row multiply each numerator by $x^{b+c+s}$, add over the allowed dotted counts, and retain even powers. In $z=x^2$ restore the finite denominator and partition series and take $[z^{r+3}]$. The resulting dimensions and the exact finite subtractions specify every rank.
