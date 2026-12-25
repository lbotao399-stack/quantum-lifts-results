# One orthogonal survivor, two symplectic survivors and the same compact quotient

[Predictions](TEST.md) · [Orthogonal ranks](RANKS.md) · [Symplectic ranks](symplectic/README.md) · [Products and relations](MARKED.md) · [Checks](receipt.txt)

Take $Sp(4)=USp(8)$ and the [relative page hypotheses](../so9_sp4_33_20261221/FIRST.md) in undeformed four-dimensional $\mathcal N=4$ SYM. Transposed Taylor row lengths are written $A=1,B=2,\ldots$, with letter number $Y$ in the subscript. At level $j=2(E+J_L)=34$ the two orthogonal predictions hold. The symplectic prediction of one copy fails.
$$
\begin{aligned}
SO(9)&:\quad
 GFD_{14}\xrightarrow{\,3\,} FECB_{14}\xrightarrow{\,1\,} EDBBB_{14},
 &194-3-1&=190,\\
Sp(4)&:\quad
 GFD_{14}\xrightarrow{\,0\,} FECB_{14}\xrightarrow{\,0\,} EDBBB_{14},
 &189-0-0&=189.
\end{aligned}
$$
Numbers on arrows are first differential ranks. At $EDBBB_{13}$ the only possible incoming orders are one from $FECB_{13}$ and two from $GFD_{14}$. The orthogonal first source is empty. Every orthogonal class at the second source outside the stable image has already left on the first page. On the symplectic side the first source is a translation of a survivor and the second is entirely stable. The third row of $EDBBB$ has size two, excluding any outgoing order. Thus the counts at $EDBBB_{13}$ are **one and two**, respectively. This excludes a second state differential here with the complete correction spaces. It supplies no separate vanishing theorem for the coefficient $Q_2$ of the supercharge.

## Full compact comparison

With energy $E$, spin components $J_L,J_R$ and internal charges $R_i$, fix the compact highest weight
$$
(j,2R_1+2J_L,2R_2+2J_L,2R_3+2J_L,2J_R)=(34,14,12,8,0).
$$
Counts below are multiplicities. The flavour dimension is $2\cdot3\cdot5/2=15$ and the right representation is a singlet. The fixed flavour differences apply separately at each value of $2J_L$. At $2J_L=2$ the contributions from the three diagrams of minimum level 34 are
$$
SO(9):\quad 0+190+1=191,
\qquad
Sp(4):\quad 0+189+2=191.
$$
In the adjacent row at $2J_L=3$ they are $303+0+0=302+1+0$. There are nineteen unequal individual diagram contributions in the full comparison. All cancel in the compact multiplicities.

| $2J_L$ | $SO(9)$ classical | Out | In | $SO(9)$ final | $Sp(4)$ classical and final | Outside marked products on each side |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 35 | 0 | 0 | 35 | 35 | 0 |
| 1 | 634 | 0 | 20 | 614 | 614 | 0 |
| 2 | 2,947 | 20 | 76 | 2,851 | 2,851 | 2 |
| 3 | 7,277 | 76 | 42 | 7,159 | 7,159 | 1 |
| 4 | 8,116 | 42 | 4 | 8,070 | 8,070 | 0 |
| 5 | 7,084 | 4 | 0 | 7,080 | 7,080 | 0 |
| 6 | 3,410 | 0 | 0 | 3,410 | 3,410 | 0 |
| 7 | 1,075 | 0 | 0 | 1,075 | 1,075 | 0 |
| 8 | 182 | 0 | 0 | 182 | 182 | 0 |
| 9 | 9 | 0 | 0 | 9 | 9 | 0 |
| Total | 30,769 | 142 | 142 | 30,485 | 30,485 | 3 |

[compact.py](compact.py) counts all terms. For equal dotted counts $k,k$ the flavour diagram is $(7-k,6-k,4-k)$ and Taylor degree $17-k$. From the transposed Taylor diagram remove vertical strips of sizes $k,k$ and subtract the count for $k-1,k+1$. This is the right singlet projection. Independently expand all magnetic weights, take the three-flavour Weyl difference and subtract the right weight two from weight zero. The two procedures give $1,9,24,23,9$ copies of Taylor diagrams at $k=0,1,2,3,4$, respectively. Only $GFD,FECB,EDBBB$ have minimum level 34. For every other diagram use the [earlier full modules](../so9_sp4_33_20261221/FIRST.md), including their higher weights. Both endpoints of a state differential have the same minimum level.

Under the [additional marked hypotheses](MARKED.md), the Laurent image has dimension $33\,146-2\,664=30\,482$ in both groups. The 2,664 constant relations agree. All three remaining copies stay outside **all** proper products and protected singles. The one orthogonal and two symplectic $EDBBB_{13}$ copies themselves enter the marked image after one division each.

This computation covers the displayed compact representations at all ten spins. Equality at inverse couplings and the other compact representations at level 34 require separate tests.

## Replay

Use Python 3.11 or later with python-flint, C++20, patch, zlib and Accelerate or OpenBLAS. Run from this directory with assertions enabled. The first two commands check the compact and product counts. The remaining commands rebuild the minors and the rational calculations. The [symplectic package](symplectic/README.md#replay) includes its own four-plane and first-coefficient checks.

~~~sh
python3 -BS compact.py
python3 -BS quotient.py
python3 -Bu arrows.py
python3 -Bu run.py
python3 -Bu sector.py
python3 -Bu marked.py B
python3 -Bu common.py
python3 -Bu time_paths.py
~~~

[State checks](receipt.txt) · [Product checks](products.txt) · [Timing and array equality](timing.txt)
