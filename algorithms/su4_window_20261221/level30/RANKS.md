# The signed cohomology and the last products

[Results](README.md) · [First charge-conjugation calculation](../README.md) · [Both signed tables](data/ranks-251.txt) · [Reverse calculation](data/ranks-239.txt)

## Exact signed ranks

For a transposed Taylor diagram $t$ of size $d$ and length of cochain $Y$, use the [complete character construction](../../su_windows_20261220/PROOF.md#complete-character-and-finite-relations). Keep $t_4\le2$ and $2d+|t_{>3}|\le30$. The 66 new diagrams add 1,978 signed cochain counts to the 8,346 through level 29. In each row of the signed tables the diagram is followed by the sign bit $b$ with charge conjugation $C=(-1)^b$, then the outgoing rank and cohomology bound for $Y=0,\ldots,d$.

We use the [same folded colour frames](../README.md#rational-dimensions) and the [filtered split reduction](../../su3_window_20261221/level36/RANKS.md). Each pivot minor bounds an actual split from below over the rationals. A selected set of target rows also gives a lower bound. The last scalar map is onto when its [terminal quotient](../../su_windows_20261220/PROOF.md#terminal-scalar-quotient) is zero. In the four-colour case the degree bound for this argument is $4d\le60$. At each step the previous independent pivot rows eliminate source directions by the complex identity. No multiplicity assumption on the surviving lengths enters these lower bounds.

For $GEC$ and $HDC$ at 239 the distributed split run supplies the ranks through $Y=13$. The same terminal theorem gives the last rank directly, including when the scalar quotient is nonempty. The traceless commuting quotient has one copy at each shape. Its charge conjugation is $(-1)^{15}=-1$. With positive sign first, the last ranks are $(1074,902-1)$ and $(803,850-1)$. Thus, at length fourteen,
$$
\begin{aligned}
GEC&:\quad 7430-6345-1074=11,\qquad 7025-6124-901=0,\\
HDC&:\quad 5853-5037-803=13,\qquad 5747-4898-849=0.
\end{aligned}
$$
These agree with the independent split at 251. The verifier reconstructs the scalar quotient and the signed cochain characters at every shape.

For each sign the dimension of the incoming and outgoing images is subtracted from the independent signed cochain count. The two fields give identical bounds. Every bound of the wrong parity $C\ne(-1)^Y$ vanishes. The signed Euler characteristic at fixed diagram and sign therefore forces all remaining upper bounds to be equalities. This fixes both incident ranks over the rationals. [verify.py](verify.py) checks the 848 Euler sums and compares every native count to the independent ordinary and folded Weyl-denominator calculation. Including the unit,
$$
7\,529\,646\,121-2\cdot3\,738\,927\,600=51\,790\,921 .
$$

## Stable columns and generators

Use the [two Weyl frames](../../so7_sp3_window_20261221/weyl.py) for the permutation representation of four eigenvalues with the constant line removed. [The diagonal calculation](data/cartan.txt) gives diagram, letter count, full diagonal dimension and rank of products of the scalar rows of degrees two through four and their translations. All such columns lift to finite closed cochains. Exact cochains have zero restriction. Once the diagonal rank reaches the rational cohomology bound, the stable dimension is fixed.

Apart from the excess and the five positions below this suffices for every position. [images.cpp](images.cpp) reconstructs finite columns from the [first](data/products-251.txt) and [second](data/products-239.txt) parent lists. A row starting with Z selects a scalar cochain. Each later row specifies a parent, its letter count, the index of the last operation and the parent column. Verify closure on every parent. Append the final images to the unreduced incoming matrix.

| Position | Diagonal rank | Incoming | With products | Difference |
|---|---:|---:|---:|---:|
| $DDDB_{11}$ | 16 | 14,582 | 14,599 | 17 |
| $FDD_{11}$ | 29 | 5,641 | 5,671 | 30 |
| $FED_{11}$ | 65 | 16,556 | 16,622 | 66 |
| $GDD_{11}$ | 74 | 11,211 | 11,286 | 75 |
| $GDD_{12}$ | 51 | 13,764 | 13,816 | 52 |

The differences are the full cohomology dimensions. For the two remaining new lowest types use the explicit cycles and duals at [251](data/witness-251.txt) and [239](data/witness-239.txt) with the [first](data/factors-251.txt) and [second](data/factors-239.txt) product bases. In each row below the middle three columns are ranks of the incoming matrix, that matrix with products appended and then with the proposed class appended.

| Position | Signed cochains | Incoming | With products | With class | Outgoing | Pairing |
|---|---:|---:|---:|---:|---:|---:|
| $BBBBBB_9$ | 720 | 470 | 470 | 471 | 249 | 1 |
| $EBBBB_{10}$ | 12,591 | 7,817 | 7,837 | 7,838 | 4,753 | 1 |

The outgoing split kills the displayed cycles. The duals kill every incoming column and the displayed products. The exact incident ranks give unit minors for lifting the cycles and the annihilators of boundaries over the integers localized at each prime. The product rank bounds below make the augmented incoming ranks exact as well, so the simultaneous annihilators lift. The nonzero pairings persist. In particular
$$
720-470-249=1,\qquad
12\,591-7\,817-4\,753=21=20+1.
$$

## Upper bounds and division

By Cayley–Hamilton and the [last-operation argument](../../su_quantum_20261221/RELATIONS.md#last-operations), any stable column in these nonbasic spaces ends in a translation or in multiplication by a quadratic, cubic or quartic scalar. These append horizontal strips of sizes one to four and increase the letter count by zero, two, three or four. The only possible parents of $BBBBBB_9$ are $BBBBBA_9$ and $BBBBB_7$, both zero. For $EBBBB_{10}$ the parents give 62 columns. The 42 independent universal identities in the next table leave at most twenty products.

[operators.cpp](operators.cpp) and [relations.py](relations.py) reconstruct 2,160 maps on the 296 spaces in the [downward closure](primary.py). The quartic scalar is selected modulo the square of the quadratic. Its pivot changes from slot zero to slot one between fields. Use the commutation of scalar multipliers, anticommutation of translations, the hook identity and the graded commutator of each differentiated multiplier with a scalar. All exchanges are returned to the initial Taylor-slot order. At a deficient intermediate diagonal rank use the [lift of the quotient by universal identities](../../su_quantum_20261221/RELATIONS.md#rational-rank-bounds). A unit minor on the identities gives the upper bound over the rationals. Equality with the finite minor makes that quotient free locally and permits extending the diagonal rows by complementary rows.

| Position | Last columns | Independent identities | Finite image | Left over |
|---|---:|---:|---:|---:|
| $EBBBB_{10}$ | 62 | 42 | 20 | 0 |
| $FDD_{11}$ | 176 | 146 | 30 | 0 |
| $DDDB_{11}$ | 120 | 103 | 17 | 0 |
| $GDD_{11}$ | 310 | 235 | 75 | 0 |
| $GDD_{12}$ | 362 | 310 | 52 | 0 |

There is no product with a lower excess factor through 30 since its minimum level is 28 and the least positive factor has level four. Subtract the unit and each connected hook of degrees two, three and four from the stable ranks to obtain the proper ranks. The [Taylor lowering composite](../../su_windows_20261220/PROOF.md#taylor-lowering) separates the two translates $DCBBB_9$ and $EBBBB_9$ from the stable image. All other excess copies are lowest. For the dotted derivatives the [intersection identity](../../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) gives
$$
51\,790\,921-51\,783\,105-19\,154\,313+19\,146\,891=394 .
$$

Finally consider the first possible gain from dividing a marked product by $\hbar^r$, where $\hbar$ is the relative loop parameter. The [lowering and shear reduction](../../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction) reduces the output to a lowest excess type and the input to relations modulo lifted lower relations. The input must have $r$ more letters, $r$ more boxes in each of the first three rows and $r$ fewer two-box tail rows. Charge conjugation forces even $r$. Each of the three lowest outputs has two or three such tail rows. Only $r=2$ remains. The inputs to $DBBBB_9, BBBBBB_9, EBBBB_{10}$ are respectively $FDD_{11},DDDB_{11},GDD_{12}$. All three last-operation remainders vanish. This exhausts the possible first gains, including changes of the regular lifts by lower relations.
