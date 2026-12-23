# A full magnetic charge at every rank

[Registered prediction](../relative_division_20261223/TEST.md) · [First maps](FIRST.md) · [Complete incidence calculation](RANKS.md) · [Product orders and controls](ORDERS.md) · [Independent checks](REVIEW.md) · [Replay](receipt.txt)

In the [ordered relative theory](../n4_d2_20261219/WARD.md) of undeformed four-dimensional $\mathcal N=4$ SYM, take $SO(2r+1)$ and $Sp(r)=USp(2r)$ for $r\ge3$. Use the [marked generators, product and closed lifts](../so9_sp4_marked_20261221/README.md) and the native parameter $\hbar$. Fix the **magnetic weights**
$$
(E;R_1,R_2,R_3;J_L,J_R)=(2r+5;2r-2,3,2;1,0),\qquad j=2(E+J_L)=4r+12 .
$$
Here $E$ is radial energy, $R_i$ the internal charges and $J_L,J_R$ the magnetic spins. Include every compact representation contributing to these weights. In particular $J_R=0$ includes the zero weight of every integer right spin.

## Result

The Laurent product rank equals the entire survivor dimension on both sides. Define the universal dimension by the [stable hook product](RANKS.md#universal-multiplicities). Subtract the following integer from it to obtain that common rank.

| Rank | 3 | 4 | 5 | Every $r\ge6$ |
|---|---:|---:|---:|---:|
| Subtraction | 352 | 425 | 444 | 447 |

All nonzero regular product columns have order zero in diagonal form at the orthogonal end. At the symplectic end exactly one has order one, all the others order zero. After removing finite state torsion, the regular product cokernels are respectively $0$ and $\mathbb Q[[\hbar]]/(\hbar)$. The two **quantum fortuitous dimensions are both zero**. The class released by division is a protected product over Laurent series. The differing orders concern a regular lattice at each weak end. This calculation does not supply the strong-coupling map.

| Rank | Level | Universal | Orthogonal classical | Incoming first rank | Outgoing first rank | Symplectic classical | Orthogonal units | Symplectic units | Laurent rank on each side |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 24 | 3,086 | 2,744 | 5 | 5 | 2,734 | 2,734 | 2,733 | 2,734 |
| 4 | 28 | 10,951 | 10,540 | 5 | 9 | 10,526 | 10,526 | 10,525 | 10,526 |
| 5 | 32 | 30,713 | 30,284 | 5 | 10 | 30,269 | 30,269 | 30,268 | 30,269 |
| 6 | 36 | 74,444 | 74,012 | 5 | 10 | 73,997 | 73,997 | 73,996 | 73,997 |
| 7 | 40 | 163,141 | 162,709 | 5 | 10 | 162,694 | 162,694 | 162,693 | 162,694 |
| 8 | 44 | 331,723 | 331,291 | 5 | 10 | 331,276 | 331,276 | 331,275 | 331,276 |

The two incident ranks shown are orthogonal. Both symplectic ranks vanish. At ranks three and four these rows recover the earlier [rank-three](../so7_sp3_window_20261221/SATURATION.md) and [rank-four](../so9_sp4_window_20261221/README.md) magnetic tables.

## What the new calculation adds

The [previous theorem](../so_sp_product_map_20261221/README.md) treats the compact flavour highest weight $(2r,3,3)$ and the right singlet. It contributes once here. The simple zero belongs to that component. At rank six it accounts for $3,287$ of the $73,997$ survivors, two outgoing pairs and no incoming pair. **The other summands have 70,710 survivors, five incoming and eight outgoing pairs at the orthogonal end.** These include a different highest flavour $(2r-1,4,3)$ with three independent orthogonal first images for $r\ge5$. Its first three row lengths do not contain the earlier highest diagram. Neither lowering the weight inside that compact representation nor translating its highest diagram generates this new diagram. The [mixed quadratic product](FIRST.md#the-new-scalar-product) is essential to the third image. It vanishes at rank four.

At rank six the universal, orthogonal and symplectic classical counts in adjacent spins are
$$
\begin{array}{c|r|r|r}
2J_L &\text{universal}&SO(13)&Sp(6)\\ \hline
3&96\,266&96\,187&96\,182\\
2&74\,444&74\,012&73\,997\\
1&51\,861&50\,407&50\,387
\end{array}
$$
In this array $R_i+J_L$ and $J_R$ are fixed. In the middle, the four possible dotted counts $s=0,1,2,3$ give the following exact arithmetic.
$$
\begin{aligned}
SO(13)&:\quad
(14\,993-336+4)+0+(59\,451-106+6)+0=74\,012,\\
&\quad 74\,012-5-10=73\,997,\\
Sp(6)&:\quad
(14\,993-337)+1+(59\,451-111)+0=73\,997,\\
&\quad 73\,996+1=73\,997 .
\end{aligned}
$$
The addition on the last line is a change in the rank of the marked image. It counts the same surviving state already included in the line above it.

## Replay

Use Python 3.11 or later with python-flint, a C++20 compiler, patch and Accelerate on macOS or OpenBLAS on Linux. From the repository root, with assertions enabled,

~~~sh
python3 -Bu algorithms/so_sp_magnetic_20261223/verify.py --matrices
~~~

Omitting `--matrices` checks the [recorded minor ranks](minors.csv), all charge sums, the [rank-six decomposition](rank6.csv), the stabilization check, the new scalar probes and the independent character. The full command also recreates the two bases and checks every changed map and augmented rank. All matrices are built in temporary directories. Earlier certified lower-rank tables and proofs are inputs. [The independent review](REVIEW.md) specifies the exact dependencies and the bounds used to pass to characteristic zero.
