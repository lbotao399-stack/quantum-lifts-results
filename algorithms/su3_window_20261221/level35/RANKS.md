# Full relative cohomology at level 35

Use the [transposed Taylor diagrams](../RANKS.md) and the [level 34 basis](../level34/RANKS.md). A diagram name gives row lengths in letters A for 1 through Z for 26. For degree $d$ the minimum physical level is $2d+|t_{>3}|$ where the second term counts the boxes below the first three rows of the diagram $t$. Thus degree at most 17 suffices. The [terminal quotient](../../su_windows_20261220/PROOF.md#terminal-scalar-quotient) uses $3d\le51$ at both primes.

## Boundary ranks

Split by the charge-conjugation sign $C$ before forming the classical differential $Q_0$. Use the [traceless finite-colour paths](../../frontier_20261220/SU3.md#rational-ranks), both orders of the colour bases and the [signed minor proof](../RANKS.md#two-finite-fields-and-the-rational-upper-bounds). Each prefix projection and each exchange preserves the corresponding multiplicity space. The [patch](panels.patch) permits caching the individual exchange inclusions and projections of a small endpoint in the [equal-letter recursion](../level34/RANKS.md#boundary-minors).

At a final packet, columns supported just on its rows need only contribute their rank and their elimination on the shared columns. [spill.inc](spill.inc) reads these columns in panels. After earlier pivots have been applied, permute the rows so the new pivots are first. For a panel with lower factor partitioned into the square unit lower triangle $L_{11}$ and the remaining rows $L_{21}$, every later column with permuted blocks $v_1,v_2$ continues as
$$
v_2-L_{21}L_{11}^{-1}v_1 .
$$
The pivot columns span the discarded directions since the pivot minor has an invertible upper factor. Apply the same row exchanges and reductions to the shared columns. This is ordinary elimination. Writing the lower factors to temporary storage preserves all entries. Whenever a kernel must be passed to a later packet the original kernel calculation is retained.

[arm.inc](arm.inc) computes one centred sum and product in a signed 16-bit lane on ARM. For $p=251,239$ the largest absolute intermediate is $125+125^2=15750$. The rounded high product uses respectively $131,137$ over $32768$. After subtracting the prime times the rounded quotient the magnitude is bounded by
$$
\frac p2+\frac{15750}{32768}\max(|251\cdot131-32768|,|239\cdot137-32768|)<181 .
$$
On the smaller interval the only possible changes of quotient lie between $125,126$ or $119,120$ in absolute value. Indeed $125\cdot131<16384<126\cdot131$ and $119\cdot137<16384<120\cdot137$. The second subtraction is exact.

A row sample may miss a pivot. At HECA and positive sign the sampled outgoing rank at length ten was 24916 at 251. [run.py](run.py) replays all rows through length ten with kernel checks at each prime, obtaining 24917. The larger minor is used at the same incidence on both sides. Every cochain dimension is checked again.

## Saturation over the rationals

At fixed sign and length $Y$ subtract the two incident rank lower bounds from the cochain dimension. Increasing either rank would decrease the two adjacent cohomology upper bounds simultaneously. [census.py](census.py) checks that every edge has a saturated endpoint before the product tests. Use the [diagonal restrictions](data/su3-35-cartan.jsonl.gz) at sign $(-1)^Y$, then the following lower bounds by [translation and lowering](../../su_windows_20261220/PROOF.md#taylor-lowering).

| Source line | $Y$ | New vertical strips | Space where the line is detected |
|---|---:|---|---|
| DDD | 9 | EDDAAA | Stable, zero restriction |
| EEE | 10 | FEEA | Stable, zero restriction |
| FEE | 11 | FEEA | Stable, zero restriction |
| BBBBB | 7 | CBBBBAAA | Modulo stable |
| DCCBB | 9 | DCCBBA | Modulo stable |
| EDDB | 10 | EDDBA | Modulo stable |
| GDD | 10 | GEDA, HDDA | Modulo stable |

All one-box predecessors of each source have zero dimension in the indicated cohomology or quotient, as checked in [seeds](../level34/census.py). Restriction commutes with translation. The three stable sources even have zero Cartan cochain space. At the opposite sign $C\ne(-1)^Y$ all the new nonzero dimensions are

| Diagram | $Y$ | $C$ | Cochains minus incident ranks |
|---|---:|---:|---:|
| EDDBA | 10 | $-1$ | $217965-100215-117749=1$ |
| FEEA | 11 | $+1$ | $53715-23744-29970=1$ |
| GEDA | 10 | $-1$ | $61775-17249-44525=1$ |
| GEDA | 11 | $+1$ | $109799-44474-65323=2$ |
| HDDA | 10 | $-1$ | $23016-5351-17664=1$ |
| HDDA | 11 | $+1$ | $49346-17890-31454=2$ |
| HDDA | 12 | $-1$ | $62869-30982-31886=1$ |

## Stable and proper products

By the [connected hook calculation](../../frontier_20261220/SU3.md#stable-image-and-proper-products) stable classes are proper here except for the individual quadratic and cubic hooks. Every factor of a proper product of length seven has length at most five and is stable. Thus the additional length-seven copy is indecomposable. Through length eleven both factors have length at most nine and carry the ordinary sign. This excludes products for every opposite class in those lengths.

At length nine leave the final translation, quadratic or cubic multiplication formal, labelled 1, 2 or 3 respectively. [relations.py](relations.py) checks all preceding stable dimensions on the required strict subdiagrams against Cartan frames, and checks every allowed horizontal strip. These earlier coordinate maps lift via the unit minors. The difference $d-Y$ never decreases. At both endpoints it is at most seven.

Use the [commutator identities](../../frontier_20261220/SU3.md#the-additional-product-at-43322). A graded commutator of an odd derivation with multiplication is multiplication by the derivative of the factor. After $k$ derivatives this multiplication has parity $k\bmod2$ in the transposed model, so the next bracket subtracts the reversed order with sign $(-1)^k$. The outer multiplication by an undifferentiated factor is even and commutes with the result. Reorder all slots by the adjacent Taylor exchanges before taking the difference. The resulting columns are genuine relations in cohomology. Their cumulative ranks give

| Diagram | Last operations | Pairs | Through one derivative on a factor | Through two | Through three | Stable upper bound |
|---|---:|---:|---:|---:|---:|---:|
| CBBBBAAA | 13 | 2 | 10 | 10 | 10 | $13-10=3$ |
| DCCBBA | 497 | 189 | 283 | 302 | 303 | $497-303=194$ |

The two bounds equal the Cartan ranks. For CBBBBAAA the computation stops as soon as this equality holds.

[parents.py](parents.py) selects 385 earlier frames. [choices.json](choices.json) specifies closed stable columns on four diagrams above the earlier saved frames. Only membership in the stable image is required of those columns. The [augmentation](../level34/supplement.cpp) carries the same appended columns across every cut, tests closure, and obtains the following ranks at $C=-1$.

| Diagram | $Y$ | Stable tried | Extra columns | Incoming | Augmented | Gain |
|---|---:|---:|---|---:|---:|---:|
| CBBBBAAA | 9 | 13 | BBBBBAA times quadratic | 10750 | 10754 | 4 |
| DCCBBA | 9 | 497 | Translation of DCCBB, CCCBB and CCBBBA each times quadratic | 68034 | 68230 | 196 |
| FEEA | 11 | 127 | None | 23928 | 23938 | 10 |
| EDDAAA | 11 | 614 | None | 89515 | 89564 | 49 |
| HDDA | 12 | 0 | GDD times quadratic | 30982 | 30983 | 1 |

The translated DCCBB line is itself [proper](../../frontier_20261220/SU3.md#the-additional-product-at-43322). Each gain reaches the full cohomology dimension. The first two rows therefore supply one and two proper classes beyond stable ones. In the next two rows the Cartan ranks are 7 and 48, leaving three and one stable classes with zero restriction. The last row proves the only opposite product.

Finally [the native audit](census.py) expands old and new diagrams, applies the [dotted intersection formula](../../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) separately to each image, and compares the signed cochains to the two Weyl characters.
