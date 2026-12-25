# $SO(7)$ and $Sp(3)$ agree at every physical charge through level 27

[Prior predictions](REGISTRATION.md) · [Physical current](PHYSICAL.md) · [Product kernel](SATURATION.md) · [First maps](FIRST.md) · [Orthogonal input](../so7_window_20261221/README.md) · [Symplectic input](../sp3_window_20261221/README.md) · [Level table](data/levels.csv) · [Checks](receipt.txt)

Take $Sp(3)=USp(6)$ and the ordered relative supercharge of undeformed $\mathcal N=4$ SYM over $\mathbb Q((\hbar))$. Count every Taylor jet and every length, including the unit, at level $j=2(E+J_L)\le27$. The [first maps](FIRST.md) give the entire change. For $SO(7)$ the source ranks at lengths eight and ten are 1,284 and 402. Every $Sp(3)$ map vanishes. Counting both ends gives
$$
4\,444\,514-2(1\,284+402)=4\,441\,142 .
$$
Of 32,198 physical positions, 739 differ classically, zero differ after lifting, and 11,102 have nonzero final multiplicity. These are dimensions without signs.

| Level | $SO(7)$ classical | First rank | $SO(7)$ final | $Sp(3)$ classical and final | Classical discrepancies |
|---:|---:|---:|---:|---:|---:|
| 24 | 380,815 | 171 | 380,473 | 380,473 | 81 |
| 25 | 641,814 | 240 | 641,334 | 641,334 | 96 |
| 26 | 1,078,395 | 369 | 1,077,657 | 1,077,657 | 138 |
| 27 | 1,803,202 | 646 | 1,801,910 | 1,801,910 | 196 |

## What the product test decides

Of the 671 symplectic components outside the classical stable image, 650 enter the marked product image after one division by $\hbar$. The other 21 remain outside every product on both sides. The [seven candidate rows](SATURATION.md#the-seven-places-where-a-relation-could-change) and [two current identities](MOMENTS.md) give a common kernel of dimension 837,072 on 5,278,193 stable inputs. Identical marked expressions therefore identify 4,441,121 components. The [charge table](data/marked.csv.gz) gives each elementary divisor count.

With the [physical hypotheses](PHYSICAL.md) the complete compact level-26 calculation at $(R_1,R_2,R_3;J_L,J_R)=(4,3,3;1,0)$ gives $120-4-3=113$ on the orthogonal side and $113$ on the symplectic side. A possible further target is one-dimensional and detected on diagonal jets. The separated Ward tests exclude a further lift near either weak end under the stated assumptions. The argument leaves open the map between the two quotient generators at dual couplings.

## Reading the paired tables

The [native table](data/native.csv.gz) uses dotted counts $n_+,n_-$, flavour counts $\theta_1,\theta_2,\theta_3$ and length $Y$. Each first image increases both dotted counts by one, decreases all three flavour counts by one and keeps $Y$. Subtract the outgoing and incoming ranks **at their respective weights**. The [physical table](data/physical.csv.gz) then adds the surviving rows using the [original charges](../../guide/reference.md). With $\Theta=\theta_1+\theta_2+\theta_3$,
$$
\begin{aligned}
2E&=\Theta+Y+2(n_++n_-),&
2R_I&=2\theta_I-\Theta+Y,\\
2J_L&=\Theta-Y+n_++n_-,&
2J_R&=n_+-n_- .
\end{aligned}
$$
This sums all 50,482 native blocks on each side. Zero columns are retained. A given physical position can have unequal native contributions.

For example the transposed diagrams $DCCB=(4,3,3,2)$ and $CBBBB=(3,2,2,2,2)$ have leading weights in flavour-first order
$$
SO(7):\ (4,3,3;1,1)_{10},\qquad
Sp(3):\ (3,2,2;2,2)_9 .
$$
Both give $(E,R_1,R_2,R_3,J_L,J_R)=(12,4,3,3,1,0)$. Each contributes one highest copy outside the classical stable image, with three components at 26 and eighteen at 27. The orthogonal copy is a classical product with a lifting factor. Its first target is zero and the incoming map lands in a different copy. The symplectic copy has no classical proper-product expression.

The last two columns measure the surviving part outside the **leading classical** stable span. Their totals are 21 and 671. The [earlier marked computation](../so_sp_product_map_20261221/THREE.md) gives the first simple zero. Equality of formal multiplicities alone does not identify operators at finite coupling or exclude nonperturbative lifts.

## Replay

From this directory use Python 3.10 or later with assertions.

~~~sh
python3 -B -S ../so7_window_20261221/audit.py
python3 -B -S ../sp3_window_20261221/audit.py
python3 -Bu probes.py
python3 -B -S compare.py
python3 -Bu diagonal.py
python3 -Bu products.py
python3 -B -S saturation.py
python3 -B -S physical.py
~~~

The two short audits and [comparison](compare.py) use the standard library. The [product tests](probes.py) use the [seven-colour dependencies](../so7_window_20261221/README.md#reproduction) and compile in a fresh temporary directory. The [two-prime output](probes.txt) includes the minors and the mixed coefficients. The comparison expands every matched diagram independently at source and target, subtracts the proved ranks, checks equality at each physical position and compares the uncompressed bytes of all three output tables.
