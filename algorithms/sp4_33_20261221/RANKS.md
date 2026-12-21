# The identity complex in degree sixteen

[Results](README.md) · [Endpoint resolution](../sp3_window_20261221/RESOLUTION.md) · [Previous bounds](../sp4_window_20261221/RANKS.md) · [Recorded ranks](receipt.txt)

## Endpoint bound

Use the two complexes $F_5^p,G^p$ of the linked resolution. In the dual twisted by the sign of the endpoints, $p$ counts odd ends. At length $Y\le16$ the counts of ordinary edges, even ends and odd ends are respectively

$$
(Y-5-p,10+p,p),\qquad (Y-11-p,22+p,p).
$$

In the first calculation an even-row weight $\lambda$ of size $2(Y-n)$ with $n\ge5$ and $\lambda_1\ge2n+2$ has $\lambda_2\le2(Y-n)-2n-2\le10$. Only one shifted exchange can occur. In the second, the positive auxiliary degrees $q$ have Laplacian bound $q(11-p)>0$ since $p+q\le5$. The leftover symmetric-edge weight has first row at most $2(Y-11-q)\le10<11$, below either quotient weight. Thus the same two lists of excess weights occur, with two odd rows of lengths at least eleven, then even rows.

For $A$ opening an edge by $yy^{\mathsf T}$, $B$ substituting $y$ for an odd end, and $\pi$ projecting to the invariant quotient, use the [same anticommutator](../sp3_window_20261221/RESOLUTION.md#the-map-between-them) with coefficients six:

$$
T=\pi B A^5/5!\colon F_5^p\longrightarrow G^{p-1}.
$$

At each unwanted highest weight the differential from $F_5^1$ has rank at most the multiplicity in $F_5^2$ minus that in $F_5^3$, by exactness above degree one and vanishing of $F_5^4$ there. The only subtraction is $7-1=6$ at $(15,11,4,2)$. The bordered determinant tests at 251 and 239 give the following same counts.

| Upper bound | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Weights | 30 | 14 | 9 | 6 | 1 | 1 | 1 |
| With one determinant pairing | 1 | 2 | 3 | 4 | 5 | 6 | 7 |

The extra row detects the cycle in every case. Put $G^p$ in resolution degree $p+2$. Independently, the folded Weyl count agrees with specialization by truncating endpoint diagrams on every cycle type up to length sixteen. The 3,567,942 identity cochains give 38,112 coordinates after joining adjacent letters, counted in diagram multiplicities.

## The odd direction

Filter by the total excess $q$ of Taylor slots over letters on the positive closed hooks. In the two summands the original lengths are $d-p-q$ and $d-2-p-q$. Use the [ordinary cut and hook correction](../sp3_window_20261221/RANKS.md#taking-the-joins-first) with five and eleven initial open paths. At the two fields the anticommutator is zero on 467,645 entries over 118 common shapes. Before tensoring by positive hooks the two ordinary cut cohomologies have dimensions 4,395 and 397. The cross map has rank 359 in the residue fields.

Cancel the corresponding unit pairs over the rationals localized at 251. In the one-pair part alone all remaining lengths are even. Its cohomology lifts, including projection onto zero positive hooks. In the total complex the remaining counts are

| $Y$ | $q=0$ | $q=1$ | $q=2$ | $q=3$ |
|---:|---:|---:|---:|---:|
| 10 | 123 | 0 | 0 | 0 |
| 12 | 923 | 838 | 475 | 91 |
| 13 | 1 | 0 | 0 | 0 |
| 14 | 2,276 | 2,433 | 605 | 0 |
| 16 | 751 | 0 | 0 | 0 |

The sole odd coordinate is $G^0$ at $GCCAA$. Its preserving kernel has dimension one in the residue field. At that diagram there is no other remaining $G$ coordinate after crossing. To check that the odd coordinate lifts, first project the restriction of stable dual cycles to the one-pair part. At this diagram the eight length-fourteen coordinates consist of three open and five single-hook coordinates. The [exterior-pair operation](../sp3_window_20261221/RANKS.md#rank-in-the-stable-complex) on the scalar restrictions has hook rank five and rank three on its kernel. These are the full bounds **before** crossing. All eight lift to actual total cycles, so no incoming map can reach the odd coordinate. In the pure two-pair subcomplex at zero closed excess it has no outgoing map after cancellation of the two-pair unit pairs and the cross pairs. Indeed the two-pair summand is a subcomplex, and a cross pair eliminates a two-pair target using a one-pair pivot. On remaining two-pair inputs the resulting map still has only two-pair values. There is no remaining length-twelve two-pair destination there. This excludes both adjacent maps. Every other diagram has even support after cancellation.

## Restriction and both bounds

The scalar restrictions span by the distinct-plane Pfaffians and the four-plane scalar count. Apply the exterior-pair operation inductively to zero-hook projections of restrictions. The upper bound on the one-hook projection is attained in all 3,271 coordinates. After its removal the rank on positive open excess is 2,988. Higher closed excess is supplied by multiplying an existing open lift with the dual positive hooks and marking none of those hooks. At $q\ge2$ an open length-twelve input could only have degree twelve and hence is scalar. The other inputs have length ten. No input requires a missing restriction. The [two-pair computation](TRANSFER.md) supplies the whole even part left by crossing. The odd coordinate has zero stable target by parity.

For $H^{12}(I)\to H^{12}(C)$, the degree-thirteen kernels are $GBBB,EBBBB,CBBBBB$. Use the [compact minor and nonzero parent](../sp4_product_20261221/RANKS.md) at the first, and the dimensions $5>4$, $2>1$ at the other two. Their independent admitted vertical strips have counts $8,4,1$ including the initial shapes. These attain every one-pair shortfall at this length by the [translation argument](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles).

At length fourteen the [diagonal table](data/cartan.txt) bounds the restriction rank from above. Indeed the image of the ideal in the stable complex evaluates to zero on the four planes. Subtract the computed plane rank from the stable dimension. The independent restrictions above attain each difference.

| Diagram | Ideal | Stable | Four-plane lower bound | Restriction rank |
|---|---:|---:|---:|---:|
| EDDB | 17 | 21 | 5 | 16 |
| FEBB | 31 | 47 | 17 | 30 |
| FDBBA | 35 | 48 | 14 | 34 |
| EEBBA | 11 | 14 | 4 | 10 |
| GDBB | 46 | 73 | 28 | 45 |
| HCBB | 37 | 64 | 28 | 36 |
| IBBB | 19 | 34 | 16 | 18 |
| HBBBA | 22 | 35 | 14 | 21 |
| GCBBA | 31 | 45 | 15 | 30 |

All other restrictions at length fourteen attain their full domain. In particular $FEE,EEEA$ use the direct restriction test, since their computed diagonal ranks alone leave one undetermined coordinate apiece.

## Products and translations

A product outside the stable span can only contain a length-eleven class of degree thirteen times the scalar quadratic. The sum of minimum levels must be at most 33, and the minimum level of a positive stable factor is four. Only $GBBB$ is eligible. Of the nine possible length-thirteen types just listed, exactly five admit the indicated horizontal two-strip.

Use the connecting map of $0\to I\to C\to C/I\to0$. Multiplication by the scalar commutes with this map, by applying $Q_0$ to the product of a lift with the scalar. Dually [delete a closed quadratic circle](quadratic.cpp) with multiplicity. Deletion commutes with the cut and with $T$ since an opened circle cannot be deleted. At positive open excess one, project to the kernel of the cross map. Evaluate the deletion there modulo the stable restriction at $GBBB$, of dimension four in five coordinates.

| Diagram | Before crossing | Cross kernel | Stable restrictions there | Rank after deletion modulo the four |
|---|---:|---:|---:|---:|
| GDBB | 28 | 26 | 25 | 1 |
| HCBB | 23 | 22 | 21 | 1 |
| IBBB | 15 | 13 | 12 | 1 |
| HBBBA | 12 | 12 | 11 | 1 |
| GCBBA | 14 | 14 | 13 | 1 |

All ranks used before taking the last quotient have matching bounds, so the unit minors prove nonvanishing over the rationals. The five products account for 1,008 components. The other four length-thirteen copies, the length-twelve copy and the three degree-thirteen length-eleven generators remain after quotienting by translations. Connected stable hooks survive independently through length eight, and the characteristic polynomial expresses every larger scalar trace and its translates as products. Expand to all charges by the [two dotted intersections](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections).
