# Primitive states and descendants at the sum of cubes

[Operators](FERMAT.md) · [Level 18](CENSUS.md) · [Two-loop action](FAN.md) · [Ranks at all couplings](COLOURS.md) · [Reproducible calculations](receipt.txt)

## Counts at fixed physical charges

For the [sum of three cubes](FERMAT.md) take the two source charges $(E,J_L)=(5,1/2),(6,1)$, with right spin $1/2,0$ respectively and the internal charge of [the three source rows](LEIGH.md#the-level-14-comparison). Thus $j=2(E+J_L)$ is 11 or 14. Count right-spin multiplets, including all flavour characters and spacetime translations. These are source spaces. A target at the same level has different physical charges. Each arrow takes cohomology of one induced differential, starting from classical cohomology.

| Level | Colours | Successive multiplicities | Extendible | Fortuitous quotient | Primitive in the quotient |
|---|---|---|---:|---:|---:|
| 11 | 3 | $33\to33$ | 33 | 0 | 0 |
| 11 | 4 | $57\to54$ | 48 | 6 | 6 |
| 11 | at least 5 | $48\to48$ | 48 | 0 | 0 |
| 14 | 3 | $51\to42\to42$ | 42 | 0 | 0 |
| 14 | 4 | $84\to75\to72$ | 42 | 30 | 24 |
| 14 | at least 5 | $48\to45\to42$ | 42 | 0 | 0 |

Extension is by a [closed trace family regular in colour](TRACE.md) at fixed charges. The last column also divides by the images of all proper products and translations. The six other directions at level 14 are exactly the six derivatives of the level-11 generators in this spin sector. No assertion of superconformal primarity is needed. For example, the level-14 operator $-\operatorname{Tr}(X[Y,B][Z,C])$ is primitive in the finite space and **extends**. It contributes zero to both quotient columns.

## Flavour resolution

Write a character as a triple of exponents modulo three for the independent scalar phases. A dual fermion carries the negative of the matching exponent, and the ghost and gauge antifield are neutral. In the source rows the exponents add to one modulo three. At cyclic charge zero the possibilities are $(1,0,0),(0,2,2),(2,1,1)$. The two other cyclic charges follow by rotating flavours. This gives a factor of three in the preceding table. The last row of either source block has only one scalar slot and hence occurs only for $(1,0,0)$.

At level 11 the two rows are $(4,0;1,0)_4,(1,0;2,1)_3$. For the character of $X$ the leading classical dimensions at $N=3,4,\ge5$ are $3,9,6$. The higher-colour images on that row have dimensions $3,6,6$. One further spin-half class is the plus translation of $\operatorname{Tr}(X L_-L_+)$, which is universally closed. It is independent of every incoming column. The ranks on the adjacent block ending at the product $SG_+$ are

| Colours | Classical columns | Corrected columns | Including $SG_+$ |
|---|---:|---:|---:|
| 3 | 24 | 24 | 25 |
| 4 | 22 | 23 | 23 |
| at least 5 | 22 | 22 | 23 |

The same three ranks on the preceding block with the translation adjoined are $25,25,26$ at $N=3$ and $17,17,18$ otherwise. The universal first maps with no identities vanish. In the colour basis of [the interpolation argument](COLOURS.md#why-the-ranks-stabilize), each map is a constant matrix times $N$ plus another times $1/N$. Its vanishing at five and six proves vanishing at every nonzero colour parameter. Hence all the specialized universal tree cycles admit regular lifts. These calculations are in [fermat.py](fermat.py).

For the other characters at level 11 the leading dimensions are respectively $3,4$ at three colours and $4,5$ at all higher colours. Every direction comes from a universal product or a scalar translation. Thus in four colours only the two [independent kernels in the character of $X$](FERMAT.md#why-the-rank-four-product-vanishes) and their cyclic partners fail the test.

## All level-14 rows

The next table gives the three classical rows in order. For the second and third rows a pair lists magnetic weights zero and one. Subtract the second multiplicity to isolate spin zero. The last column gives the ranks removed by the first and second outgoing differentials. The full incoming ranks equal their tree ranks.

| Phase | Colours | Undotted | Middle | Last | Removed |
|---|---|---:|---|---|---|
| $(1,0,0)$ | 3 | 5 | $12,7$ | $1,1$ | $2,0$ |
| | 4 | 12 | $20,13$ | $1,1$ | $3,1$ |
| | at least 5 | 6 | $14,10$ | $1,1$ | $1,1$ |
| $(0,2,2)$ | 3 | 2 | $6,5$ | $0,0$ | $0,0$ |
| | 4 | 4 | $7,6$ | $0,0$ | $0,0$ |
| | at least 5 | 2 | $7,6$ | $0,0$ | $0,0$ |
| $(2,1,1)$ | 3 | 2 | $8,6$ | $0,0$ | $1,0$ |
| | 4 | 2 | $9,7$ | $0,0$ | $0,0$ |
| | at least 5 | 1 | $9,7$ | $0,0$ | $0,0$ |

For $(1,0,0)$ the [three-block computation](COLOURS.md#the-sum-of-cubes) counts both spins before subtraction. The total outgoing increments at the two magnetic weights are $2,0$ for three or at least five colours and $5,1$ for four colours. The second increment in loop order always originates on the undotted row. At four colours it is one and the first rank on singlets is $5-1-1=3$. The [full incoming cochains](FAN.md) include the three-input operation. [singlets.py](singlets.py) verifies the composition of outgoing and incoming matrices before trace identities and checks descent through the identities at both arrows.

For the other two characters the last row is absent and the first maps on universal tree cohomology vanish. The universal two-row ranks are 162 and 204, the tree ranks, both at six colours and at the other tested parameters. The same two-power argument as at level 11 applies. The shorter flavour blocks are checked by [flavours.py](flavours.py).

## Measuring extension

Let $D$ be the outgoing universal matrix **before** imposing identities, at the given colour parameter. Its domain has $d$ word coordinates. Let $B$ be the matrix of finite identities on that domain and the complete incoming columns. By the [constant-rank argument](COLOURS.md#why-the-ranks-stabilize) the kernel of $D$ specializes from regular colour families. The dimension of its image modulo $B$ is
$$
 \dim\frac{\ker D+\operatorname{im}B}{\operatorname{im}B}
   =d-\operatorname{rank}D-\operatorname{rank}B+\operatorname{rank}(DB).
$$
Indeed the kernel of $D$ on the column space of $B$ has dimension $\operatorname{rank}B-\operatorname{rank}(DB)$. This formula allows a universal column to become exact at the selected finite rank. Using the universal cohomology dimension instead would overcount at several charges. For the undotted projection adjoin every coordinate of the two later rows to $B$. To measure the joint span with specified finite cycles add their columns only inside the last rank.

In the character of $X$ the two magnetic image dimensions are $16,8$ at three colours and $19,11$ otherwise. The singlet image therefore always has dimension eight, four of them visible on the undotted row. At $N=4$ the antisymmetric derivatives of both completed level-11 operators increase the weight-zero image from 19 to 21. They have spin zero. [The code](singlets.py) uses the divided-jet raising operator, replacing a minus dot by a plus dot with coefficient $p+1$ on a jet with $p$ plus dots. It lowers the completed highest state to obtain the minus partner before taking the derivative. The raised and lowered derivatives both vanish.

## Excluding all products and translations

At level 14 no spacetime derivative reaches a zero-dot word. Since each trace has at least two letters, an undotted proper product at length five must split as $2+3$. The slot splits are $2+5,3+4,4+3$. A positive loop operation always adds both dots. Even on dividing by any power of $\hbar$, the undotted projection of every marked product lies in the span of ordinary products of classical cycles. This upper bound allows *all* finite identities on each factor.

For $(1,0,0)$ the exact rank of these products is three at each colour dimension. Representatives in trace columns are
`XX XAA`, `XY YBB` and `XZ ZCC`.
For $(0,2,2)$ the products are `ZZ YBB` and `YY ZCC`. For $(2,1,1)$ the product is `YZ XAA`. Their factors have the [universal quantum completions](FERMAT.md#what-remains-at-three-colours). For $(1,0,0)$ the extra undotted primitive `XYBZC` $-$ `XBYZC` $-$ `XYBCZ` $+$ `XBYCZ` is closed even in universal words and its triangle is zero. The code verifies rank four after it is added. These account for all four extendible undotted directions there. At middle weight the two-letter products give magnetic ranks $9,6$ at three colours and $12,9$ otherwise. The derivative of $i\operatorname{Tr}(X[Y,B]L_+)$ gives one more singlet, for a total of four. For the other two phases ordinary bilinear products already give all one and two middle singlets respectively.

At four colours in the character of $X$, identities and incoming undotted boundaries have rank 38. All universal tree cycles increase this to 44. The five columns in `five()` of [singlets.py](singlets.py) increase it to 49. Two columns are exchanged with their partners by swapping $Y,B$ and $Z,C$. The fifth is [the two-loop cancellation](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state). For **each** column with leading word held fixed, its image belongs to the span of the outgoing identities and the two complete lower correction blocks. This is a solvability test with arbitrary corrections. Equivariance permits projection of a solution to spin zero while fixing its undotted row.

The corresponding explicit lists in `extra()` of [flavours.py](flavours.py) add two and one independent directions in the other two phases and pass their complete correction tests. Thus the $3(5+2+1)=24$ independent directions remain outside after subtracting all extendible cycles, all proper products and all translations. Together with the six differentiated states they exhaust $72-42=30$.
