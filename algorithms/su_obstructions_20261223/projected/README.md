# The four-colour singlet at level 36

[Source selection](../TEST.md) · [Two hidden products](HIDDEN.md) · [Ordered actions](WARD.md) · [Control record](control.txt) · [The exceptional-group singlet](../../g2_d2_20261219/README.md)

In the [ordered relative theory](../../su_quantum_20261221/SATURATION.md#the-two-complexes) of $SU(4)$ take positive charge conjugation, thirteen letters and the undotted flavour singlet of degrees $(6,6,6)$. Under the [formal closure and product assumptions](../../su3_window_20261221/RANKS.md#formal-differentials) its unique classical generator survives every perturbative differential. The direct second term is necessary for closure on the representative below. The induced second map has rank zero on a one-dimensional source and a 92-dimensional target.

Use [transposed Taylor rows](../../su_windows_20261220/PROOF.md), with $A=1,B=2,\ldots$. Write $Y$ for the letter count and $Q_0$ for the classical split. A page differential $d_r$ at order $r$ removes $r$ of each flavour, adds $r$ of each dotted direction and changes $Y$ by $1-r$. The [shear identities](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) restrict the image of this top to the diagram obtained by shortening the first three rows by $r$ and inserting $r$ twos. Each row in the next table is taken relative to the **original** source. Dotted charges come first.

| Order | Top | Charges | $Y$ | Classical multiplicity | Induced rank |
|---:|---|---|---:|---:|---:|
| 0 | FFF | $(0,0;6,6,6)$ | 13 | 1 | |
| 1 | EEEB | $(1,1;5,5,5)$ | 13 | 0 | 0 |
| 2 | DDDBB | $(2,2;4,4,4)$ | 12 | 92 | 0 |
| 3 | CCCBBB | $(3,3;3,3,3)$ | 11 | 0 | 0 |
| 4 | BBBBBBB | $(4,4;2,2,2)$ | 10 | 1 | 0 |

From order five the third remaining length is smaller than the inserted rows, so no compact top is allowed. Positive-order incoming maps require negative dotted counts. The generator stays outside the Laurent image of protected products since a first or later division supplying this undotted leading class would require the same negative dotted counts. The [division rule](../../su_quantum_20261221/SATURATION.md#the-two-complexes) thus gives one quantum fortuitous singlet in this channel.

## Classical ranks and a generator

The [split calculation](ranks.py) uses [finite-colour path frames](../../su4_window_20261221/level30/RANKS.md#exact-signed-ranks) at 251. All displayed incoming and outgoing ranks initially give lower bounds over the rationals. The last column gives independent [diagonal product minors](colour4.py) at **both** 251 and 239 where indicated.

| Top | $Y$ | Cochains | Incoming | Outgoing | Difference | Diagonal minor |
|---|---:|---:|---:|---:|---:|---:|
| FFF | 12 | 80,670 | 29,105 | 51,550 | 15 | 15 |
| FFF | 13 | 109,428 | 51,550 | 57,877 | 1 | |
| FFF | 14 | 97,902 | 57,877 | 40,011 | 14 | 14 |
| EEEB | 11 | 554,872 | 210,369 | 344,503 | 0 | |
| EEEB | 12 | 700,509 | 344,503 | 355,786 | 220 | 218 |
| EEEB | 13 | 585,337 | 355,786 | 229,551 | 0 | |
| DDDBB | 11 | 792,081 | 402,674 | 389,407 | 0 | |
| DDDBB | 12 | 622,050 | 389,407 | 232,551 | 92 | 92 |
| CCCBBB | 11 | 141,261 | 90,611 | 50,650 | 0 | |
| BBBBBBB | 10 | 5,279 | 3,486 | 1,792 | 1 | 1 |

The adjacent product bounds at FFF force both incident ranks at thirteen, giving $109\,428-51\,550-57\,877=1$. A stable class of length thirteen would have negative sign because a polarized trace of degree $k$ has sign $(-1)^k$ and translation leaves both length and sign unchanged. To test proper products use the [last-operation reduction](../primaries/PROOF.md#upper-bound-of-one-at-gff). The [four-colour census](../../su4_window_20261221/level30/data/su4-30.json.gz) first departs from stable products at level 28, and $28+28>36$. Move translations off a stable factor by classical Leibniz and use polarized Cayley–Hamilton. Every term ends with a translation or multiplication by a scalar invariant of degree two, three or four. Horizontal removal from this three-row rectangle leaves only the following parents.

| Last step | Parent | Sign | $Y$ | Cochains | Incoming | Outgoing |
|---|---|---|---:|---:|---:|---:|
| Translation | FFE | $+$ | 13 | 103,882 | 56,974 | 46,908 |
| Quadratic | FFD | $+$ | 11 | 49,021 | 18,321 | 30,700 |
| Cubic | FFC | $-$ | 10 | 13,786 | 4,314 | 9,472 |
| Quartic | FFB | $+$ | 9 | 2,227 | 483 | 1,744 |

All four differences vanish. The class is independent of every such product and translation, including those of lower survivors.

## Representative and first equation

Let $O_0$ be the [single free column](chain.py) after the incoming pivot coordinates have been removed. Set the free entry to one, solve the independent outgoing equations by the same unit minor and restore the omitted coordinates by zero. Exactness of the ranks makes all remaining equations automatic. The representative is rational with denominators prime to 251. Its reduction is checked on 97,902 rows.

Write $Q_1,Q_2$ for the first and second ordered corrections. Since the EEEB length-thirteen space has zero cohomology, $d_1[O_0]=0$. On cochains, after removing the flavour determinant from FFF and inserting the two dotted slots, all three horizontal strips must be retained. They give GEE, FEEA and EEEB. The full first class vanishes by the shear identities, and $Q_0$ preserves diagrams, so there is a solution in every block.

For the source charges after one shift take a section $S$ of the split on its image, block by block. Use the pivot columns and independent rows of the signed solve in EEEB. Elsewhere choose the first independent columns and then the first independent rows on these columns. Restrict to those rows, invert the minor and place the solution in those column positions, using zero for the other coordinates. A zero block has zero section. The complete affine solution is
$$
O_1=-S Q_1O_0+Z,\qquad Q_0 Z=0.
$$
Every homogeneous correction at the indicated charges is allowed. At EEEB the nullity of the split is $700\,509-355\,786=344\,723$. Modulo the $344\,503$ boundaries it is 220. The [two additional products invisible to diagonal restriction](HIDDEN.md) account for the difference $220-218=2$.

## The obstruction

Only EEEB can contribute to the DDDBB projection under $Q_1$. The first row of GEE or FEEA remains longer than four after removing a vertical triple. Thus it suffices to evaluate the particular EEEB solution in this projection. The sole incoming first differential to the DDDBB top at twelve letters is from EEEB at twelve, by the [incident-pair rule](../../su3_window_20261221/level36/PARTNERS.md#all-incident-pairs). All 220 copies are stable products with closed lifts, and the 92 DDDBB copies also have closed lifts. The entire target therefore remains on the second page.

The [ordered Ward calculation](WARD.md) gives
$$
Q_0 Q_2 O_0=-Q_1^2 O_0,\qquad
Q_0 Q_1 O_1=Q_1^2 O_0.
$$
Neither term in $Q_2 O_0+Q_1 O_1$ is separately closed. Their sum is closed. A change of $Z$ contributes a first image. Replacing $O_0$ by $O_0+Q_0 H$ changes the first solution by $Q_1 H$ up to a cycle and the second residual by $-Q_0 Q_2 H$ up to a first image. This removes the dependence on all choices.

By the [Cartan image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) the induced image has zero diagonal. Restriction is injective by the matching dimension and diagonal minor 92. Therefore
$$
d_2[O_0]=[Q_2O_0+Q_1O_1]=0 .
$$
The same argument on later pages applies to the one-dimensional fourth target. Injectivity on these spaces persists because the columns are protected and all incoming images restrict to zero. The third target is already zero. This is an all-order conclusion for one generator in the filtered relative theory. No matching of the physical current or nonperturbative calculation enters the argument.

## Reproduce

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce), enable assertions and run the following commands from this directory. The signed solves can be run separately. Each command creates its own scratch directory. The [record](control.txt) combines the signed ranks at 251 with diagonal checks at both primes and component checks at 251. The three main signed rows were obtained with the threaded split calculation on the cluster. The scripts give the same signed matrix problems for a local replay. The EEEB solve and the independent augmented solve both yield rank 355,786 at twelve letters.

~~~sh
python3 -Bu colour4.py
python3 -Bu ranks.py FFF
python3 -Bu ranks.py EEEB
python3 -Bu ranks.py DDDBB
python3 -Bu ranks.py later
python3 -Bu hidden.py
python3 -Bu ward.py
python3 -Bu chain.py --stage corrected
~~~

For the last command use `--stage source` to stop after constructing the cycle or `--stage raw` to stop after the first image and the ordered Ward check.
