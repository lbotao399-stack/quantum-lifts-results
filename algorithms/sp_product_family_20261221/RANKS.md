# From the identity complex to the complete spin block

[Result](README.md) · [Rank descent](DELETION.md) · [Five-plane minors](adjacent.py) · [Stable character](counts.py)

At fixed $R_i+J_L=(2r,3,3)_i$ for internal labels $i=1,2,3$ and right spin $J_R=0$, the [native charge equations](../su3_window_20261221/PHYSICAL.md#complete-harmonic-spaces) give, in flavour-first order,

$$
(2r-s,3-s,3-s;s,s),\qquad Y=2r+6-s-2J_L,\qquad s=0,1,2,3.
$$

Here $s$ is the common dotted count, $Y$ the number of letters. Use the flavour highest multiplicity and dotted singlet throughout. All positive jets are included.

## Identity ranks

Use the stable trace complex $C$, its ideal of finite identities $I$ and the native classical differential $Q_0$. At fixed $s$ the [projected deletion map](DELETION.md) identifies the ideal complexes for all $r\ge5$. In the table the entries are in order from $Y=2r+2$ up to $2r+6-s$. The last column counts the image of ideal cohomology in stable cohomology.

| Group | $s$ | Outgoing $Q_0$ ranks on $I$ | $\dim H(I)$ | Rank into $H(C)$ |
|---|---:|---|---|---|
| $SO(2r+1)$ | 0 | 16,114,185,60,0 | 0,0,10,1,1 | 0,0,10,0,1 |
| | 1 | 167,350,189,0 | 1,0,44,0 | 1,0,44,0 |
| | 2 | 93,56,0 | 7,1,5 | 7,0,5 |
| | 3 | 1,0 | 2,0 | 2,0 |
| $Sp(r)$ | 0 | 16,116,188,60,0 | 0,0,11,0,1 | 0,0,11,0,1 |
| | 1 | 171,358,193,0 | 1,0,46,0 | 1,0,45,0 |
| | 2 | 98,58,0 | 7,0,5 | 7,0,5 |
| | 3 | 1,0 | 3,0 | 3,0 |

For the orthogonal rows apply the four compact Weyl factors to the [complete eleven-colour length table](../so11_window_20261220/data/so11.csv.gz). All ranks into stable cohomology that exhaust the domain remain full by deletion. At odd length the stable space vanishes by [circle inversion](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations).

For $Sp(5)$ use the [four-plane minors](../sp4_product_20261221/RANKS.md#eight-symplectic-colours) and surjectivity from rank five to four at each length. These give lower bounds on outgoing ranks and on ranks augmented by commuting symbols. In the latter case the derivative of the symbol is the symbol of the derivative, since a trace can commute to $\operatorname{Tr}(X^2)$ only if it was that trace. The last two rows already have identical dimensions at both ranks. For the first two rows, [adjacent.py](adjacent.py) generates the following additional integer tests by closing all twelve ends in $11\cdot9\cdot7\cdot5\cdot3=10395$ ways. The columns are the same projected split and commuting coefficients as in the [rank-four calculation](../sp4_product_20261221/RANKS.md). The two determinant columns give the size and residue modulo $1000003$.

| $s$ | $Y$ | Recipes | $Q_0$ | Augmented |
|---:|---:|---:|---|---|
| 0 | 14 | 4701 | 188, 253606 | 199, 762229 |
| 0 | 15 | 7285 | 60, 56801 | |
| 1 | 12 | 1767 | 171, 619850 | 172, 196665 |
| 1 | 13 | 8101 | 358, 641714 | |
| 1 | 14 | 14069 | 193, 272885 | 238, 545730 |

Each row before compact projection has at most $10395\cdot15\cdot126$ signed unit summands, within signed 32-bit range. The projected integer products have their own checked bound. The linear tests can lose rank through collisions. Only nonzero minors enter the lower bounds.

At $s=0$ the equalities $16+116=132$ and $188+60=248$ make all four bounds exact by $Q_0^2=0$. Similarly at $s=1$, $171+358=529$ and the terminal dimension is $193$. Thus

$$
315-116-188=11=199-188,\qquad
597-358-193=46,\qquad 238-193=45.
$$

The only possible ambiguity in the last column is $45$ or $46$. The [nonzero class from the contact calculation](CONTACTS.md) proves $45$ at every rank. That argument uses the already injective $s=0$ row and the upper bound one on this kernel.

## Five diagonal planes and higher ranks

For the middle and outgoing even lengths the stable character and the independent lower bounds from [actual translated products](../sp4_product_20261221/products.py) give

| $s$ | $Y$ at rank five | Stable | Detected on five planes | Lost |
|---:|---:|---:|---:|---:|
| 0 | 14 | 241 | 230 | 11 |
| 1 | 14 | 581 | 536 | 45 |
| 2 | 12 | 1190 | 1183 | 7 |
| 3 | 12 | 75 | 72 | 3 |

The symplectic images give the matching upper bounds. To pass to higher ranks take the commuting symbol of a stable class vanishing on $r$ planes. It is determined by the terms with more than $r$ traces. Indeed products with at most $r$ factors are independent on $r$ planes by their leading distinct-plane sums, with the exterior signs. Commuting symbols distinguish stable classes by the [hook calculation](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations).

Trace counts above $r$ consist of all quadratic factors, or, when $Y=2r+4$, one quartic and $r$ quadratic factors. The derivative on these upper terms is onto the preceding upper terms after highest projection. Its transpose multiplies by the pure quadratic variable. At ranks five and six the two spaces have the same dimensions $52,88,105,4$ for $s=0,1,2,3$ by [planes.py](planes.py). This counts commutative monomials on one trace, then graded symmetric products of the quadratic trace species and optionally one quartic. At rank seven and above there are at least seven quadratic factors and only six transverse slots. Every upper term is divisible by $\operatorname{Tr}(X^2)$. Division preserves highest weight since the divisor is highest and even. Thus multiplication in the highest spaces is bijective and so is projected deletion, its adjoint in the symmetric tensor pairing.

On a class vanishing on $r$ planes, taking the coefficient of the extra plane as in [rank descent](DELETION.md) gives a class vanishing on $r-1$ planes. Terms with at most $r$ factors cannot contribute to the lower upper terms. This proves injectivity on the kernel of diagonal restriction, so the four losses cannot grow. The four symplectic identity images give their matching lower bounds at each rank. In particular **all symplectic outgoing directions are visible on diagonal jets**.

## Counting the physical copies

At length $Y$ subtract from the stable dimension the last column of the first table at $Y$. Add the dimension of the kernel of that map at $Y+1$. This is the exact sequence of $I\to C\to C/I$. Below the first identity use zero entries for $I$.

[counts.py](counts.py) builds $H(C)$ from every even length $Y\ge2$ and every excess $e$ of Taylor degree over length from 0 through 3. A single circle has transposed hook $(Y,1^e)$ by exterior powers of the relative angles. Use three horizontal and two vertical strips. A generator of multiplicity $m$ with weight monomial $z$ including its excess contributes $(1-z)^{-m}$ for even total flavour count and $(1+z)^m$ for odd. The logarithmic derivative in Taylor degree gives the integer recurrence in the file. The Weyl subtraction includes weights with transverse entry four before projecting.

At rank five the stable entries are

$$
\begin{array}{c|rrrr|r}
2J_L & s=0 & 1 & 2 & 3 & \text{total}\\ \hline
3&0&1389&0&177&1566\\
2&241&0&1190&0&1431\\
1&0&581&0&75&656
\end{array}
$$

The subtractions from the three stable totals for $SO(2r+1)$ are $1,15,46$ and for $Sp(r)$ they are $1,17,48$. The middle orthogonal entries include two additions from odd ideal lengths. In detail,

$$
\begin{aligned}
SO(11)&\colon (241-10+1)+(1190-7+1)=1416,\\
Sp(5)&\colon (241-11)+1+(1190-7)=1414 .
\end{aligned}
$$

Thus the orthogonal middle subtraction is $(10-1)+(7-1)=15$ before pairing, and $17$ after the two first images. The symplectic middle subtraction is $11-1+7=17$ already classically.
