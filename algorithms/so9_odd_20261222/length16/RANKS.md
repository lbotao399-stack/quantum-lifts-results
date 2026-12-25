# The source of the length-sixteen pair

[Compact comparison](README.md) · [Both reductions](receipt.txt) · [Endpoint code](replay.py) · [Six target columns](product.cpp)

Use the [orthogonal resolution](../../so11_window_20261220/RESOLUTION.md) with the [nine-colour pivots](../../so9_window_20261221/RANKS.md#saturation). Let $C$ be the stable trace complex and $I$ its ideal of identities in nine colours. The transposed Taylor diagram $KCC=(11,3,3)$ has degree $d=17$. At length $Y$ the number of marked edges is ten, with $Y-10\le7<10$. Write $p$ for the number of odd ends and $q$ for the sum of the excesses of the positive closed hooks, so $Y=d-p-q$.

## The restriction at even length

At $q=0$ the character and the endpoint paths give the same dimensions. The preserving cut has the following unit pivots over the rationals localized at either 251 or 239. Each last entry subtracts both adjacent pivot counts.

| $p$ | Dimension | Pivots out | Remaining |
|---:|---:|---:|---:|
| 0 | 1,161 | 1,160 | 1 |
| 1 | 6,052 | 4,853 | 39 |
| 2 | 12,025 | 7,172 | 0 |
| 3 | 12,867 | 5,683 | 12 |
| 4 | 8,051 | 2,368 | 0 |
| 5 | 2,828 | 460 | 0 |
| 6 | 495 | 35 | 0 |
| 7 | 35 | 0 | 0 |

Tensoring with the positive hooks in [replay.py](replay.py) gives the following upper bounds for $H^Y(I)$.

| $Y$ | Multiplicities by $(p,q)$ | Bound |
|---:|---|---:|
| 17 | $(0,0):1$ | 1 |
| 16 | $(1,0):39,\ (0,1):40$ | 79 |
| 14 | $(3,0):12,\ (2,1):22,\ (1,2):20,\ (0,3):3$ | 57 |

For the dual of the inclusion $I\to C$, use the [exterior-pair substitution](../RANKS.md#restricting-the-even-lengths) on $KCB,JDB,JCC,JCBA,LBB,KBBA$. Their open coordinates lift to total cycles by the lower-degree calculation. All six have injective inclusion on cohomology at the lengths used. With the exact one-hook part subtracted by the preserving section, the 150 columns at length sixteen have ranks $40$ on one hook and $39$ on the remaining open rows. At length fourteen the 152 columns give $22$ and $12$. No first-drop pivot is required in either calculation.

For $q=3$ the three leading terms come from $HB$ with $CCA,DBA$ and $J$ with $CCA$. These length-ten scalar bases are restrictions. Any term marking the positive factors lowers their total excess.

For $q=2$ a single hook leaves an open base of degree eleven or thirteen with $p=1$. If that hook is marked the remaining closed excess is at most one. Two positive hooks require two copies of $BA=(2,1)$ and a length-ten base of degree eleven. For each of $JA,IB,HC,HBA,GBB$, [the quartic test](../short.cpp) gives rank one from a $DA$ hook on the scalar dual of $F,F,DB,DB,DB$, respectively. Leaving $DA$ and one $BA$ unmarked would leave at most $14-4-2=8$ edges available for ten marks. Thus the two unmarked $BA$ factors give the required graded exterior square. These projections reach all twenty coordinates. Altogether the restrictions span $40+39=79$ and $3+20+22+12=57$ residual coordinates.

## The product line

The [ten-letter image](../../so9_sp4_window_20261221/FIRST.md#two-degree-eleven-sources-of-length-ten) from $ECC=(5,3,3)$ has coefficient $-84$. Its line in $DBBB=(4,2,2,2)$ is fixed by the [quadratic annihilator](../../so9_sp4_window_20261221/FIRST.md#locating-the-first-line-without-a-fit). Multiply the source by a polarized sextic in the first row. The first differential is a derivation and the sextic has a closed completion. Its image is the corresponding product at $JBBB=(10,2,2,2)$.

The scalar dual at $JBBB$ has $23$ columns and restriction rank $17$. On the six remaining columns the following evaluations use the two independently reduced bases in [the replay](receipt.txt). Each entry lists columns two and three. The other four vanish in the respective field.

| Degrees deleted | Modulo 251 | Modulo 239 |
|---|---|---|
| $6$ | $(110,124)$ | $(-62,41)$ |
| $4,2$ | $(43,-93)$ | $(-73,29)$ |
| $2,4$ | $(43,-93)$ | $(-73,29)$ |
| $2,2,2$ | $(-43,93)$ | $(73,-29)$ |

In particular each product is nonzero over the rationals. The source outside the stable image injects into $H^{17}(I)$ by the connecting homomorphism. This gives
$$
1\le\operatorname{rank}d_1\le\dim H^{17}(I)\le1.
$$
Thus the four products span one rational line. The odd bound is attained, which eliminates the last possible residual differential at length seventeen. The two even-length dual restrictions above therefore give the exact ranks. The sequence of $I\to C\to C/I$ now gives

| $Y$ | $\dim H^Y(C)$ | $\dim H^Y(I)$ | Stable image | Outside | $\dim H^Y(C/I)$ |
|---:|---:|---:|---:|---:|---:|
| 12 | 54 | 0 | 54 | 0 | 54 |
| 14 | 332 | 57 | 275 | 0 | 275 |
| 16 | 166 | 79 | 87 | 1 | 88 |

All other lengths vanish in the finite complex at $KCC$. The extra source is a proper product. The stable classes here are proper products by the characteristic equation and translation. The third row has size three, so the [page shift](../../so9_sp4_window_20261221/FIRST.md) permits only the first outgoing order. There is no row of size two below the third row for an incoming order. The sole possible source for $JBBB$ is $KCC$. This leaves $88-1=87$ and $6-1=5$ at length sixteen.
