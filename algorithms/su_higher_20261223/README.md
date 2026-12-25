# A second-page map with 158 target copies in $SU(3)$

At level $j=38$ the ordered relative complex of undeformed four-dimensional $\mathcal N=4$ super Yang–Mills has the following complete positive charge-conjugation channel. With two dotted degrees first, three flavour degrees last and $Y$ the letter count, its compact tops give
$$
d_2:\quad (0,0;11,4,4)_{13}\longrightarrow (2,2;9,2,2)_{12},
\qquad 1\longrightarrow158,\qquad \operatorname{rank}d_2=0 .
$$
Both multiplicities are **after** the first differential. Each compact representation has flavour dimension $8\cdot1\cdot9/2=36$ and dotted spin zero. The source lies outside the protected trace products. It is a translate of a proper product involving an extra class, so the calculation supplies no new generator. For [a rational choice of representative](CLOSURE.md), the direct and iterated terms have nonzero and opposite classical differentials. The nonzero [exceptional-group control](../g2_d2_20261219/README.md) has a different target test.

We use the [ordered jets and Ward identities](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map), [formal product and closure assumptions](../su3_window_20261221/RANKS.md#formal-differentials) and [Cartan image theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The statement concerns this filtered supercharge. Identifying a physical energy coefficient or continuing to other couplings requires additional input.

## Classical ranks

Use the [signed finite-colour path bases](../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds). The transposed Taylor rows are encoded $A=1,B=2,\ldots$. An order $r$ shifts the two dotted degrees up by $r$, each flavour down by $r$ and the length to $Y+1-r$. In the table each pair of split ranks is initially a pair of **lower bounds**. The last column counts independent restrictions of protected products to diagonal jets.

| Rows | $Y$ | Cochains | Incoming $Q_0$ | Outgoing $Q_0$ | Upper bound on cohomology | Diagonal |
|---|---:|---:|---:|---:|---:|---:|
| KDD | 12 | 2811 | 312 | 2480 | 19 | 19 |
| KDD | 13 | 7995 | 2480 | 5514 | 1 | 0 |
| KDD | 14 | 12372 | 5514 | 6846 | 12 | 12 |
| JCCB | 12 | 38594 | 11723 | 26571 | 300 | 300 |
| JCCB | 13 | 56417 | 26571 | 29846 | 0 | 0 |
| IBBBB | 12 | 25569 | 12600 | 12811 | 158 | 158 |
| IBBBB | 13 | 19890 | 12811 | 7079 | 0 | 0 |

The boundary minors at 251 and 239 lift to rational lower bounds, using the [colour frames and prefix elimination](../su3_window_20261221/RANKS.md#two-finite-fields-and-the-rational-upper-bounds) with $3d\le57$ for total Taylor degree $d$. Cartan minors at 251 lift as well. Every classical boundary restricts to zero, so the indicated products are independent in cohomology. At positive sign the KDD bounds vanish at all other lengths. The signed Euler characteristic with even lengths positive gives
$$
19-\dim H^{13}(KDD)^+ +12=30 .
$$
Both incident ranks at every displayed entry are therefore exact over the rationals. A length-thirteen stable class would have sign $(-1)^{13}=-1$.

## Representative and complete first equation

For $O_0$ use the first-flavour translation of the positive [JDD class at length thirteen](../su3_window_20261221/level36/RANKS.md). A rational representative can be selected as follows. In the ordered signed path basis of JDD project to the compact highest weight. For each nonpivot coordinate of the outgoing split in turn set it to one and the other free coordinates to zero, solving the pivot equations on independent rows. Take the first resulting kernel vector independent of all columns of the incoming split. The JDD ranks ensure one such vector modulo boundaries. Apply the right Taylor append in flavour one. The [lowering test](REVIEW.md) gives eight times the original class on lowering back. In particular $Q_0 O_0=0$ and $[O_0]\ne0$.

The [filtered shear identities](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) imply that on a page a nonzero map subtracts $r$ from each of the first three rows and inserts $r$ twos below them. This follows by applying the map to the dotted-first highest weight and generating with the opposite shears. The sign is unchanged. KDD has no incoming first map and its sole outgoing multiplicity is JCCB at length thirteen, which is zero. At IBBBB the only incoming first map is from JCCB at length twelve. All 300 classes have closed completions. The third row of IBBBB has length two so it has no outgoing first map. These are the complete incidences, including the first images that can change a second obstruction.

The chain-level first equation may have more components. Remove the flavour determinant from KDD and insert a symmetric pair in transposed slots. From JCC the horizontal strips of size two give
$$
LCC,\quad KDC,\quad KCCA,\quad JEC,\quad JDCA,\quad JCCB .
$$
Use each block of the length-twelve split at $(1,1;10,3,3)$ and positive sign. For that block take the first independent columns in order, then the first independent rows on those columns. On the column space let $S$ take the entries on those rows, invert the selected square submatrix and put the result on the selected columns with zero elsewhere. On a zero block take the zero section. For JCCB this square has size $26571$. On the other diagrams existence follows from the vanishing of the full first class, since $Q_0$ preserves diagrams. This gives the exact affine solution
$$
O_1=-S Q_1O_0+Z,\qquad Q_0Z=0 .
$$
Here $S$ acts block by block and $Z$ ranges over **all** classical cycles of the correction charges, including homogeneous components outside the displayed projections. The equality $Q_0 S Q_1O_0=Q_1O_0$ follows because the selected columns span the image and restriction to the selected rows is injective on it. One can include any other compact types before projection, since the equations commute with the even rotations.

## Direct and iterated terms

For the native ordered $Q_2$, nilpotence through order two gives
$$
\begin{aligned}
Q_0 Q_2O_0&=-Q_1^2O_0,\\
Q_0 Q_1O_1&= Q_1^2O_0,\\
d_2[O_0]&=[Q_2O_0-Q_1 S Q_1O_0+Q_1 Z].
\end{aligned}
$$
Changing $O_0$ by $Q_0 H$ changes the particular solution by $Q_1H$ up to a cycle. The second residual then changes by $-Q_0 Q_2H$ up to a first image. Every such first image in the target is zero in classical cohomology. The same argument works for an arbitrary representative of a cycle added to $O_1$.

The sum is closed. Its restriction to the Cartan vanishes by the page product identity after multiplication by a power of the scalar discriminant. The [restriction argument](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) cancels this polynomial on diagonal jets, including their exterior variables. Restriction is injective on the whole $158$-dimensional target multiplicity by the last two rows and the first incidence calculation. Hence the full induced rank is zero. This reasoning evaluates the class of the sum without assigning an individual cohomology class to either term. [A second check](REVIEW.md) transports a closed lift from lower degree.

## Reproduction

[Prospective test](TEST.md) · [Checks](REVIEW.md) · [Execution record](receipt.txt)

From the repository root, use the [level-36 dependencies](../su3_window_20261221/level36/README.md#reproduce).

~~~sh
python3 -B algorithms/su_higher_20261223/verify.py --matrices
python3 -Bu algorithms/su_higher_20261223/ordered.py
~~~

The [script](verify.py) first screens all third rows of length at least four at the specified new levels. The 42 four-colour, 52 five-colour and 44 three-colour source diagrams have no negative Euler characteristic when each sign is oriented toward its stable parity. This screen misses the extra KDD class. No vanishing conclusion for the other diagrams follows from it. Only the three indicated diagrams undergo the complete signed split and diagonal calculation here.
