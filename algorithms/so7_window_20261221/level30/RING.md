# State pairs, divided products and constant relations

[Classical proof](RANKS.md) · [Arrows](data/arrows.csv) · [All product shifts](data/orders.csv) · [Partner bounds](data/partners.csv)

Use the [two Ward identities](../../n4_d2_20261219/WARD.md) and [current action on marked expressions](../../so7_sp3_window_20261221/MOMENTS.md) in the ordered relative complex. Write $Q_0,Q_1,Q_2$ for the classical, first and second coefficients of the supercharge. The page map $d_r$ of order $r>0$ changes the letter number $Y$ to $Y+1-r$. For the first nonvanishing value of a constant marked relation the new length is instead $Y-r$. Both operations require the same change of transposed Taylor rows $t$,
$$
t\longrightarrow
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots),
\qquad t_3\ge2+r.
$$
Here $A=1,B=2,\ldots$ in row codes. The [comparison](duality.py) checks every weight of both diagrams, including the order-$r$ displacement in both dotted variables. A stable class has a closed lift. First images vanish under [Cartan restriction](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md).

## The orthogonal first differential

At eight use the [coefficient $-60$](../../so7_sp3_29_20261221/FIRST.md#orthogonal-ranks) from $CCC$ to $BBBB$. Translating this arrow supplies one copy at every admissible vertical extension. At ten use the product with the quadratic hook. The two [seed minors](../../so7_sp3_window_20261221/FIRST.md#multiplying-the-first-image) on $DBBBA,CBBBAA$ are multiplied and translated by the [exchange recursion](../../so7_sp3_29_20261221/first.py) up to target degree fourteen. Each projected column is the restriction of an actual finite dual. In the two seminormal conventions the verifier checks the symmetry of the scalar pair and alternation of each translation string. In every case we attain the smaller of the source dimension outside stable traces and the stable target dimension minus its diagonal rank. The latter bound applies because products map into the stable span by the first-page derivation rule. The only additional length-ten bottom copy, $ECCAA$, has a wholly stable first target, and the images of its translates are stable too.

The sums of the weight counts in [the arrow table](data/arrows.csv) are
$$
\begin{aligned}
Y=8&:\quad 2\,649,\\
Y=10&:\quad 6\,919,\\
2\,649+6\,919&=9\,568 .
\end{aligned}
$$
At ten the quotient left over is precisely the admitted vertical extensions of $DCCB$ and $ECCAA$. Their first images can be made zero by taking the kernel after all product inputs have been included. Equivalently subtract the known ranks per diagram, as in [duality.py](duality.py). Their third rows are at most three. For the remaining odd classes only $EDCB_{11},FCCB_{11}$ have a potential positive shift. The next argument settles both.

## First coefficients at length twelve

For the universal complex $C$ and identity ideal $I$, a reduced relation in the tested types can be represented at leading order as $P_0=A_0+Q_0K$, with $A_0$ a cycle in $I$. There are no incoming first images in length twelve. If $P_1$ is the first coefficient of its closed marked lift, the first finite remainder has connecting class
$$
Q_0(P_1-Q_1K)=-Q_1A_0 .
$$
Every class of $H^{12}(C)$ is represented by a marked expression, and the connecting map at eleven is injective. First use the [three-pair minors](data/third.txt). At these six source diagrams the finite cohomology at eleven is zero, so no ambiguity from a connecting class occurs at the source. The adjacent rational rank check is in [the finite tests](RANKS.md#fourteen-finite-tests).

At the two new length-eleven types with a possible outgoing map, $EDCB$ and $FCCB$, the first coefficients from $FED$ and $GDD$ span the entire one-dimensional targets. Each is a first-page cycle. Indeed on the connecting images this is $Q_1^2=-Q_0Q_2-Q_2Q_0$ on $I$. The coefficients preserve $I$ since they commute with finite specialization. Equivalently divide the finite closed representative $P-QK$ by $\hbar$, the loop parameter, before reducing it. This proves that all odd first differentials vanish. The only possible positive-order outgoing shifts here were of order one. The other sources after $d_1$ are stable or have third row at most three. Hence the survivor count is
$$
20\,642\,218-2(9\,568)=20\,623\,082 .
$$

Now use $EDCB,FCCB$ themselves at length twelve. On the kernel of $H^{12}(I)\to H^{12}(C)$ the induced $Q_1$ vanishes by the just proved finite first differential, using the connecting map. Thus the ranks on all identity cycles give independent first coefficients of marked relations. The [two-pair computation](relations.py) uses the entire source kernel and all incoming target columns and checks the anticommutator. Each nonzero minor lifts at the full adjacent ranks. At the other tested types the three-pair argument applies. The upper bounds in the last column are the finite length-eleven dimensions at the targets.

| Source | Target | Minor at 251 | Minor at 239 | Rank = upper bound |
|---|---|---:|---:|---:|
| FED | EDCB | $-39$ | $-92$ | 1 |
| GDD | FCCB | 33 | $-28$ | 1 |
| GEC | FDBB | $-91$ | $-74$ | 2 |
| HDC | GCBB | 79 | 116 | 2 |
| ICC | HBBB | 72 | $-9$ | 1 |
| FFC | EEBB | | | 0 |
| EDCB | DCBBB | 62 | $-56$ | 1 |
| FCCB | EBBBB | $-97$ | 29 | 1 |

At $HCC,GDC,FDCA$ include the [previous three simple zeros](../../so7_sp3_29_20261221/RING.md#first-coefficients) with all their weights through 30. For the orthogonal end the simple rank is
$$
462+528+210+8+10+2(27)+2(35)+28+8+10=1\,388 .
$$

## Full common kernel

After subtracting incoming first images the orthogonal leading rank is $20\,630\,392-9\,568=20\,620\,824$. Compare with [the symplectic orders](../../sp3_window_20261221/level30/RING.md). In every one of the 424 diagrams and at every length the leading rank plus the simple rank agrees. The leading and divided reductions are independent since the latter lie entirely in odd length and the shift at a fixed order is injective on diagrams.

Test the kernel of the map to three diagonal planes. There are 41 possible nonempty shifts at 36 input types, counting also those into previous images. Outside these types the leading rank equals the diagonal rank and there is no destination. The diagonal kernel there is an exact constant kernel. For the remaining types the [six-plane calculation](../../sp3_window_20261221/level30/planes.py) uses identical trace polynomials at both ends. Six planes attain the universal dimension at every input used. Three planes attain the diagonal ranks. Starting from constant relations, multiply, translate and apply the [quartic derivation](../../so7_sp3_29_20261221/RING.md#why-the-quartic-current-preserves-constant-relations). These operations preserve constant relations on **both** sides. The [rank test](../../sp3_window_20261221/level30/span.py) needs the universal rank, diagonal rank and the sum of leading and simple ranks. All three agree diagram by diagram. Consequently the same independent propagated columns attain the upper bound on constant relations on both sides, including every possible higher coefficient. In particular the constant dimensions at $EDCB_{12},FCCB_{12}$ are $69-13-1=55$ and $77-19-1=57$.

Remove state torsion first. The independent leading and once-divided columns give a basis of the saturation in regular cohomology because their reductions are independent and the proved constant kernel has complementary dimension. Over the Laurent field $\mathbb Q((\hbar))$ the full kernel is the scalar extension of that constant kernel. We obtain
$$
\begin{aligned}
20\,620\,824+1\,388&=20\,616\,249+5\,963=20\,622\,212,\\
26\,258\,690-20\,622\,212&=5\,636\,478,\\
20\,623\,082-20\,622\,212&=870 .
\end{aligned}
$$
Thus sending each marked expression to the same expression preserves every relation and product through the cutoff. The two regular product cokernels have free rank 870 and respectively 1,388 and 5,963 simple factors killed by $\hbar$. Their difference $4\,575$ is the determinant valuation of the marked identification from the orthogonal end to the symplectic end, summed over the window. No such determinant has been assumed for the unmarked complement.
