# Two surviving odd copies at $Sp(4)$ and level 34

[Registered test](../TEST.md) · [Classical ranks](RANKS.md) · [State shifts](data/states.csv) · [Product shifts](data/marked.csv) · [Replay](receipt.txt)

Take $Sp(4)=USp(8)$ in the [relative complex of undeformed four-dimensional $\mathcal N=4$ SYM](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). Write $A=1,B=2,\ldots$ for transposed Taylor row lengths, $Y$ for the number of letters and $j=2(E+J_L)$ for the level, with energy $E$ and left spin component $J_L$.

At $EDBBB_{13}$ the prediction of **one** survivor fails. In the trace ideal $I$ the classical cohomology in length fourteen has dimension sixteen. Its image in the universal trace complex $C$ has rank fourteen. The universal length-thirteen group vanishes. The exact sequence for $I\to C\to C/I$ gives
$$
\begin{aligned}
\dim H^{13}(C/I)&=16-(5+9)=2,\\
\dim H^{14}(C/I)&=14-(5+9)+0=0.
\end{aligned}
$$
At the minimum level the flavour rows are $(5,4,2)$ and the dotted counts are $(2,2)$. Thus the two copies give
$$
2\,\frac{(5-4+1)(4-2+1)(5-2+2)}2=30
$$
components. The product of the earlier $EBBBB_{11}$ with the scalar quadratic has rank one here. One copy remains after quotienting by classical products and translations. [Both copies are divided products](#two-simple-zeros) under the marked hypotheses.

The [classical quotient by the stable image, proper products and all Taylor translations](RANKS.md#proper-products) has three new lowest types at level 34. Each occurs once at length thirteen. Their minimum-level component counts are
$$
\begin{aligned}
FCBBB&:\quad 4\cdot2\cdot6/2=24,\\
EDBBB&:\quad 2\cdot3\cdot5/2=15,\\
GEBB&:\quad 3\cdot4\cdot7/2=42.
\end{aligned}
$$
These give $24+15+42=81$ components of new classical generators. The two first coefficients below decide the divided image at $EDBBB$ only.

## All state shifts

Use the [same page and translation hypotheses](../../so9_sp4_33_20261221/FIRST.md) and the [Cartan image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). For the order-$r$ obstruction $d_r$ with $r\ge1$, a source of shape $t$ requires $t_3\ge r+2$. The only destination is
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y+1-r}.
$$
Universal classes lift by closed products. On their complement [shifts.py](shifts.py) finds 15 possibilities through 34. Six targets vanish. Four more inject on four planes.

| Source | Order | Target | Dimension and plane rank |
|---|---:|---|---:|
| $GCCAA_{12}$ | 1 | $FBBBAA_{12}$ | 28 |
| $GDCAA_{12}$ | 1 | $FCBBAA_{12}$ | 249 |
| $HCCAA_{12}$ | 1 | $GBBBAA_{12}$ | 137 |
| $EEDB_{13}$ | 2 | $CCBBBB_{12}$ | 1 |

The five remaining shifts have order one.

| Source | Target | Entire source |
|---|---|---|
| $GCCB_{11}$ | $FBBBB_{11}$ | Translation of $GBBB_{11}$ |
| $ECCBB_{11}$ | $DBBBBB_{11}$ | Translation of $EBBBB_{11}$ |
| $FECB_{13}$ | $EDBBB_{13}$ | Translation of $FEBB_{13}$ |
| $HCCB_{13}$ | $GBBBB_{13}$ | Two products |
| $GDCB_{13}$ | $FCBBB_{13}$ | Two products |

Each parent in the first three rows has third row two. Translation intertwines the first differential. In the other rows the [product calculation](RANKS.md#proper-products) uses length-eleven survivors and quadratic hooks. The derivation identity gives zero. This proves vanishing inductively on every page, with the full space of homogeneous corrections.

In particular the incoming orders at the odd target are exhausted by
$$
d_1\colon FECB_{13}\longrightarrow EDBBB_{13},\qquad
d_2\colon GFD_{14}\longrightarrow EDBBB_{13}.
$$
The first source is the translate above. The second has $403-101=302$ copies, all in the stable image. No order can leave $EDBBB_{13}$.

## Two simple zeros

Use the [ordered marked product and connecting formula](../../so9_sp4_marked_20261221/REMAINDERS.md#the-first-coefficient). Write $Q_r$ for the coefficient of the loop parameter $\hbar$ to power $r$ in $\mathbf Q$. For a closed product $P$ with classical relation $P_0=A_0+Q_0K$, where $A_0\in I$, the first coefficient after subtracting $\mathbf QK$ satisfies
$$
Q_0(P_1-Q_1K)=-Q_1A_0 .
$$
At $FECB_{14}$ the map $H^{14}(I)\to H^{14}(C)$ has rank $134-1=133$. Its kernel is the connecting image of $FECB_{13}$. For any representative $X$ of this latter copy lifted to $C$, $Q_1 Q_0X=-Q_0Q_1X$ represents the negative connecting image of its first state differential. This vanishes by the translation calculation. The operation therefore factors through all 133 relations. Its range lies in the two-dimensional connecting image at $EDBBB_{13}$.

[Eight vectors and eight annihilators](../marked.py) give the following first two rows and columns at primes 251 and 239. The split for $FECB_{14}\to FECB_{15}$ has rank 37,560 and that for $EDBBB_{13}\to EDBBB_{14}$ has rank 6,248. The computation checks both kernels by multiplying back, then checks closure of the eight outputs.
$$
\begin{aligned}
33(-10)-(-27)(-16)&=-762\equiv242\pmod{251},\\
(-59)(-85)-(-102)(-53)&=-391\equiv87\pmod{239}.
\end{aligned}
$$
The attained split ranks allow lifting the tests to the localized rationals. The nonzero determinants give rank two. Since $H^{13}(C)=0$, both divided outputs are independent modulo leading products. These are two simple zeros in the regular product map. There is no state lift of either copy.

## Counts through 34

[Levels](data/levels.csv) · [Taylor ranks](data/sp4.json.gz) · [All native weights](data/sp4.csv.gz) · [Compact weights](data/compact.csv) · [Totals and hashes](data/summary.json)

| Quantity including the unit when applicable | Level 34 | Through 34 |
|---|---:|---:|
| Charge tuples | 1,491 | 12,425 |
| Length blocks | 23,667 | 163,254 |
| Nonzero blocks | 6,456 | 42,979 |
| Finite cochains | 82,314,775,395 | 148,110,920,189 |
| Classical and formal survivor dimension | 79,460,163 | 198,308,979 |
| Classical stable image | 79,450,674 | 198,291,773 |
| Classical proper products | 79,451,628 | 198,270,663 |
| Outside both spans | 6,216 | 12,925 |
| Also modulo dotted translations | 4,437 | 10,076 |
| Instead modulo all Taylor translations | 1,821 | 4,163 |

Use the [dotted-first charge conversion](../../so9_sp4_33_20261221/README.md#tables), including right spin $J_R$ and the three internal charges $R_i$. At $(j,2R_1+2J_L,2R_2+2J_L,2R_3+2J_L,2J_R,2J_L)=(34,14,12,8,0,2)$ the minimum-level Taylor contributions are
$$
\dim GFD_{15}+\dim FECB_{14}+\dim EDBBB_{13}=0+189+2=191.
$$
With all lower-level Taylor shapes included the compact multiplicity is **2,851**, of which 2,842 are leading marked products. The two neighbouring multiplicities at $2J_L=3,1$ are 7,159 and 614. The product shift uses $Y-r$ instead of $Y+1-r$. The table includes every candidate before division. The two minors determine the gain at $EDBBB_{13}$ alone. The [orthogonal test](../RANKS.md) exhausts the potential second source on the first page. The [full compact comparison](../README.md) includes the other diagrams. No continuation to inverse couplings is assumed.

## Replay

Use the [degree-sixteen dependencies](../../sp4_33_20261221/README.md#replay). From this directory run

~~~sh
python3 -BS run.py --audit
python3 -BS shifts.py
python3 -Bu run.py
python3 -Bu planes.py
python3 -Bu ../marked.py C
~~~

The first two commands check the native ranks, quotients and shifts from stored diagrams. The last three rebuild the restriction calculation, four-plane lower bounds and first coefficients in separate temporary directories. The earlier levels must reproduce the stored degree-sixteen rows.
