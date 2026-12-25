# The direct term is necessary for one representative

In the [positive-sign level-38 channel](README.md) both summands of the corrected second obstruction can individually fail to be closed. There is a rational representative with
$$
Q_0Q_2O_0=-Q_1^2O_0\ne0,\qquad
Q_0Q_1O_1=Q_1^2O_0\ne0
$$
for **every** first correction. These are identities of cochains. The class of the sum is zero. Indispensability here is for this choice of representative in the specified ordered complex.

## Choosing the representative

Use the [same signed paths](README.md#classical-ranks). In this calculation a packet string records the nonsingle letters in order, so BBC means two doubles and one triple. Write $A$ for the length-thirteen split on KDD and $B$ for the preceding split. Their sizes are $12372\times7995$ and $7995\times2811$. The ranks are $5514,2480$. [ordered.cpp](ordered.cpp) adjoins successively the kernels on the first two column prefixes to $B$.

| Last packet | Width | Modular kernel dimension | Augmented rank |
|---|---:|---:|---:|
| BBBBBB | 1947 | 316 | 2480 |
| BBBBC | 6106 | 1444 | 2481 |

In the second kernel basis the selected column is 1414, counting from zero. At 251 take that vector extended by zeros. Lift its free entries for the **full** $A$ to centred integers, then solve the independent pivot rows of $A$ on the pivot columns using the first unit minor in lexicographic order of columns then rows. The full rank theorem gives a rational cycle reducing to precisely this vector. The rank gain over $B$ certifies independence of boundaries. Thus this is a nonzero representative in the same multiplicity line as the translated class. There is no assumption that the truncated kernel has a lift supported on the same packets. The calculation at 239 chooses its own witness by the same rule.

## Projection of the two triangles

Apply the [undotted operation](../su3_d1_20261221/COMPONENTS.md) to the selected column. Project onto JCCB. Only BBBBB and BBBC occur in the reduction. The projected image is closed. On the second step keep the BBC packet of IBBBB at length thirteen. The [row constraints](REVIEW.md#projection-and-quotient-checks) imply that only JCCB can contribute, even before passing to cohomology. A pair of doubles can only return a single and a double. Consequently BBBBB cannot reach BBC, and for the BBBC input precisely the following active types can occur.

| Active sizes | Output sizes | Number of unordered choices |
|---|---|---:|
| 1 and 2 | 1 and 1 | $9\cdot3$ |
| 2 and 2 | 1 and 2 | $3$ |
| 2 and 3 | 1 and 3 | $3$ |

Use the [colour factor and ordinary transposed slots](../su3_d1_20261221/COMPONENTS.md#colour-and-order). In an active pair of sizes $i,j$, the surplus consists of $i+j-3$ slots. Move $k$ initial slots of the first block and $i+j-3-k$ initial slots of the second to the front in that order, preserving the order within the rest. Evaluate the remaining vertical triple on the flavour determinant. Insert the dotted horizontal pair, putting its first dot on a single and the other dot **before** the surplus on the second letter. In ascending $k$ the coefficients of the pair Casimir difference $K$ and its output exchange $TK$ are

| Sizes | $K$ | $TK$ |
|---|---|---|
| 1, 2 | $1$ | $0$ |
| 2, 2 | $-4/3,\ 2/3$ | $-2/3,\ 4/3$ |
| 2, 3 | $3/2,\ 1,\ 1/6$ | $1/2,\ 1,\ 1/2$ |

For the component check, use [the ordered triangle](../n4_d2_20261219/WARD.md#the-ordered-integral) with barycentric second-input arguments $0\le a_2\le b_2\le1$. If the input blocks have $r,s$ dots, respectively, both surplus sets must go to the same endpoint in the retained output. The two integrals for the second and first endpoints are respectively
$$
2\int_0^1 b_2^{s+1}(1-b_2)^r\,db_2,\qquad
2\int_0^1 a_2^s(1-a_2)^{r+1}\,da_2 .
$$
The remaining sign is fixed by the [native odd differences](../g2_d2_20261219/checks/components.py). Exchange of unequal outputs uses their original graded sign. [ordered.py](ordered.py) compares these labelled components to all surplus placements on the signed exterior averages over the rationals, including repeated dots, both output orientations and vanishing entries. The five systems have $6,36,36,90,90$ rows and ranks $1,2,2,3,3$, including the right-hand sides. This derives the coefficients independently of testing closure.

[dotted.hpp](dotted.hpp) passes the removed triple and inserted pair through every spectator, summing over intermediate diagrams. After all spectators the diagram common to JCCB minus the triple and IBBBB minus the pair is IBBB. The highest-line Taylor factors are nonzero. In each step, first fill the first three rows by the three flavours in row order. Removing a vertical strip across these rows takes the flavour determinant. The two new boxes lie in the next row below all existing rows, giving the dotted determinant. The old and new dotted rows in the second step couple to the determinant squared with multiplicity one. Equivalently the successive horizontal additions below the three flavour rows have one path at each step, and the flavour determinant tensor products subtract one full column each. The selected factor has no dependence on the colour path.

## Reduced values

Suppress the common product of the two nonzero Taylor factors and the two colour factors of the [triangle convention](../su3_d1_20261221/COMPONENTS.md#colour-and-order). The coefficient of $Q_1^2O_0$ on row zero of BBC and the support count in its 8879 rows are

| Prime | First entry | Nonzero entries |
|---:|---:|---:|
| 251 | 49 | 8686 |
| 239 | $-41$ | 8691 |

The unit pivots, small integer denominators and signed colour frames permit reduction. Nonvanishing in the first field already proves the rational claim. The [order-two identity](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) gives the opposite coefficient for $Q_0Q_2O_0$ without an independent evaluation of the three-input integral. The first equation gives the displayed coefficient for $Q_0Q_1O_1$. Adding any classical cycle to $O_1$ leaves this latter coefficient invariant.

As a sign check the projected anticommutator of $Q_0,Q_1$ vanishes on a separate full KDD trial and on a BBBC trial in JCCB projected to BC in IBBBB. The two BC inputs to the cancellation have respectively 2511 and 2503 nonzero entries at the two primes. An earlier trial also filled the DC input, requiring operations on a four-slot letter outside this restricted routine. That test failed and is excluded. The routine now asserts its input domain. The actual first image has no such component. The [execution record](receipt.txt) supplies both replays.
