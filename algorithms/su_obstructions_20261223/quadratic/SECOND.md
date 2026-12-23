# A product of a first-order source through second order

[Classical columns](README.md) · [Level-36 pair](../../su3_d1_20261221/README.md) · [Ordered Ward equations](../../n4_d2_20261219/WARD.md) · [Product hypotheses](../../su_quantum_20261221/SATURATION.md)

In $SU(3)$ at negative charge conjugation and thirteen letters, the first and second induced differentials vanish on **all three HGF copies**. Consequently they also vanish on the two-dimensional translated subspace of HGG. The [separate first-map calculation](../transfer/README.md) proves that the two other HGG columns lift independently at first order.

## Straightening the level-36 pair

Use $Q=Q_0+\hbar Q_1+\hbar^2 Q_2+\cdots$ in the ordered relative complex. Take a classical cycle $x$ on the nonstable FFF line at eleven letters. Its first image $v=d_1[x]$ lies in the stable EEEB space at eleven letters. It is a flavour and dotted singlet with charges $(1,1;5,5,5)$. Take a closed universal lift $\widehat v$ of a preimage, also denoting its finite evaluation by $\widehat v$. Choose the leading universal cycle in the compact top of EEEB. This is possible on cochains by the Schur decomposition, since the classical split and the evaluation preserve that decomposition. An exact change of the leading cycle extends by a full boundary. Choose a compact singlet correction $x_1$ by solving the first equation. Then
$$
X=x+\hbar x_1,\qquad
QX=\hbar\widehat v+\hbar^2 R+O(\hbar^3),\qquad Q_0R=0 .
$$
Here $R=Q_2x+Q_1x_1-\widehat v_1$ has charges $(2,2;4,4,4)$ and length ten. The singlet condition alone allows more than one Taylor diagram.

Take any [reverse shear](../../n4_d2_20261219/WARD.md#the-line-integral) $\bar P=\bar P_0+\hbar\bar P_1$. At the leading level $\bar P_0x=0$ since the source has no dots, and $\bar P_0\widehat v_0=0$ by the top choice. Write
$$
\bar P X=\hbar W+O(\hbar^2),\qquad \bar P\widehat v=\hbar U+O(\hbar^2).
$$
The second expression exists already on universal traces. Its first coefficient is a universal classical cycle with negative sign at length ten. All universal classes at that length have positive sign by the [connected trace calculation](../../su_quantum_20261221/SATURATION.md#the-two-complexes). Thus $[U]=0$ also after evaluation. From $Q\bar P X=-\bar P QX$ at the two successive orders,
$$
 Q_0 W=0,\qquad
 \bar P_0[R]=-[U]-d_1[W]=0 .
$$
Indeed $W$ has level 35 where [every first map vanishes](../../su3_window_20261221/level35/PARTNERS.md). The [joint reverse kernel](../../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts) at these compact labels contains only the DDDBB top. Its sign-negative length-ten multiplicity is zero. This is the signed entry checked in [the replay](verify.py). Hence there is an $x_2$ with $Q_0x_2=-R$. Replacing $X$ by $X+\hbar^2x_2$ gives
$$
QX=\hbar\widehat v+O(\hbar^3).
$$
This step uses the full cochain equation even for diagrams absent from the induced map.

## Relations through first order

For a universal leading class of length $Y$ and sign $(-1)^Y$, evaluate a homogeneous closed lift in the finite complex modulo $\hbar^2$. Its class there is independent of the lift. After matching the leading terms by a boundary, the order-one difference is a universal cycle of length $Y-1$ and sign $(-1)^Y$. It is exact by the same parity argument. This also treats every identity that is zero already on universal cohomology.

Consider next a classical relation only after finite evaluation. Take the compact top of an input diagram through level 36 with at most four rows. Subtract the full boundary of a primitive of its leading evaluation. Its order-one residue is a classical cycle of length $Y-1$ and opposite sign to the stable classes at that length. It is closed on the first page because the original lift is closed. The [only hit through 36](../../su3_window_20261221/level36/PARTNERS.md) has ordinary stable sign, so the residue cannot be that hit. Any nonzero class of the residue would survive and supply a new product direction after one division. In the [complete product calculation through 36](../../su_quantum_20261221/README.md#the-two-changes-at-level-36) the only such direction comes from length ten, positive sign and input charges $(3,3;3,3,3)$. The compact top at those charges is CCCBBB, of six rows. Thus the residue is exact on every input top in question.

Other components of the same relation follow by compact operations and the flavour-to-dot substitutions from the top. The classical evaluation kernel is a Taylor submodule. Apply the corresponding chain symmetries to the vanishing modulo $\hbar^2$ and use the lift independence just proved. This extends the assertion to the entire relation, including components at higher physical levels. In particular the four-row condition is imposed on the diagram of the input top, before any substitutions.

Now use [the last-operation presentation](README.md#stable-images-with-zero-diagonal) for GFEB at thirteen letters. At a parent from the level-36 census, every finite relation used in passing to its actual basis has the property just proved. Above the census, the elimination uses only propagated parent relations or identities on universal traces. Each subsequent multiplication or translation preserves exactness modulo $\hbar^2$ by the chain identities. Projecting a classical word onto a Taylor component is implemented by linear combinations of its polarized inputs and compact components. Equivalently, the kernel through first order is preserved by the leading Taylor actions, by lift independence. Thus no assumption that a classical trace identity holds unchanged for the quantum product is needed.

The presented dimension at GFEB is $1841-1732=109$, attained by $109$ independent diagonal evaluations. Consequently **every** classical stable relation there is generated by the relations used in that calculation. Every closed universal lift in this component with zero leading diagonal is a finite boundary modulo $\hbar^2$.

## The three HGF columns

Two HGF copies are stable. For the third, the nonstable GFF line at eleven letters is represented modulo stable classes by a one-flavour translate of $x$. Its first image is nonzero by the [lowering test on $v$](../primaries/PROOF.md#the-negative-sign). The [classical product matrix](README.md#product-and-translation-witnesses) shows that the quadratic from this GFF quotient spans HGF modulo its two stable columns.

Let $A$ first apply that odd translation, then multiply on the left by the even polarized scalar quadratic using the marked product, then project onto the specified compact flavour type. Include the indicated linear combination of polarizations in $A$. Its leading operation adds three undotted slots. On $\widehat v_0$ it preserves the simultaneous reverse kernel, as reverse shears contract dotted slots. Thus its leading output has GFEB top, with charges $(1,1;7,6,5)$. Its diagonal vanishes because the [first image restricts to zero](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) and the classical operations preserve that vanishing. The preceding relation calculation gives a finite primitive $K$ through order one,
$$
 A\widehat v=QK+O(\hbar^2).
$$
The graded intertwining identity is $QA=-AQ$. It follows that
$$
 Q(AX+\hbar K)=-\hbar A\widehat v+\hbar QK+O(\hbar^3)=O(\hbar^3).
$$
This constructs the required corrections for the third column. Adding any homogeneous classical cycle $Z$ to the first correction changes the second residual class by $d_1[Z]$, which is zero on the second page. The undotted top admits no incoming positive-order differential. Appending to HGG commutes with the ordered differential in the graded sense, proving the assertion for both independent translated columns.
