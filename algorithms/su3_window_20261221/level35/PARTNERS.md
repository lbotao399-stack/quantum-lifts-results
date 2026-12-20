# The seven second-order channels at level 35

Use the [ordered relative complex](../RANKS.md#formal-differentials) and separately the [unitary current and radial graph](../PHYSICAL.md). Translating a lower-level class gives the translate of its earlier induced map at the first nonzero order, as in the [previous induction](../level34/PARTNERS.md). The closed generators and quantum product kill the formal action on the stable image. The separated short-operator Ward identity kills the leading physical graph action there. The [discriminant calculation](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) for the former and the [separated scalar insertion](../PHYSICAL.md#two-separated-insertions) for the latter force zero Cartan restriction of the first image.

## Adjacent weights

At a compact highest weight of a source diagram $t$ outside the stable image, let $p$ and $l$ count twos and ones below its first three rows. The dotted degrees are $(p+l,p)$. A common shift $r$ of both dotted degrees preserves the three shifted internal charges and lowers twice the left spin $d-Y$ by one exactly for
$$
t'=(t_1-r,t_2-r,t_3-r,2^{p+r},1^l),\qquad
Y'=Y+1-r,\qquad C'=C .
$$
The [compact quotient](../PHYSICAL.md#all-physical-partner-shifts) allows $-p\le r\le t_3-2$. In the ordered relative complex $r$ is positive and gives the order. [census.py](census.py) checks the [list](data/partners.csv) a second time by matching conserved charges and spin without a shift interval.

At level 35 the 33 physical shifts have 18 nonempty targets. Of 16 positive shifts eight have nonempty targets. At every shift the target Cartan rank equals its full signed dimension. This rules out a first nonzero coefficient of the physical graph action and a first nonzero relative differential. The argument includes all copies in a multiplicity space. The level is conserved, so this also excludes incoming hits.

## Corrected relative map

For a classical source $O_0$ and any first correction $O_1$,
$$
Q_0 O_1=-Q_1 O_0,\qquad
d_2[O_0]=[Q_2 O_0+Q_1 O_1].
$$
The only nonempty first-order target at level 35 is CBBBBBA at length nine and negative sign. Its dimension and Cartan rank are both three. In particular $d_1=0$ on both copies at DCCBBA. The solution set of the first equation contains every addition $O_1\mapsto O_1+Z$ with $Q_0 Z=0$. It changes the second class by $d_1[Z]=0$.

| Source | $Y,C$ | Copies | Target at $r=2$ | $Y'$ | Dimension | Cartan minor |
|---|---|---:|---|---:|---:|---:|
| EDDBA | $10,-$ | 1 | CBBBBBA | 9 | 3 | 3 |
| FEEA | $11,+$ | 1 | DCCBBA | 10 | 59 | 59 |
| GEDA | $10,-$ | 1 | ECBBBA | 9 | 341 | 341 |
| GEDA | $11,+$ | 2 | ECBBBA | 10 | 145 | 145 |
| HDDA | $10,-$ | 1 | FBBBBA | 9 | 192 | 192 |
| HDDA | $11,+$ | 2 | FBBBBA | 10 | 100 | 100 |
| HDDA | $12,-$ | 1 | FBBBBA | 11 | 17 | 17 |

Thus the **sum** of the two terms has zero class for all nine columns. The separate terms need not represent classes. The [nonzero corrected second differential in $G_2$](../../g2_d2_20261219/README.md) uses both.

## Physical charge one

With the [same physical hypotheses](../PHYSICAL.md#charge-one), transfer the [microscopic insertion](../../instanton_current_20261220/INSERTION.md) onto perturbative cohomology. Write $\tau$ for the complex coupling, $d$ in this equation for the induced charge-one coefficient, $A^{(0)}$ for the perturbative ket connection and $c^{(0)}$ for the current coefficient. Then
$$
(2\pi i+\partial_\tau)d=d A_{\rm in}^{(0)}-A_{\rm out}^{(0)}d+c^{(0)}d .
$$
The two connections and current coefficient start at power at least two of $g_{\rm YM}$. The derivative on the remaining Laurent series raises degree by two. Hence its putative lowest log polynomial $P$ satisfies $2\pi iP=0$. Every charge-one entry vanishes under these assumptions. The conjugate orientation follows by the radial adjoint.

[physical-su3.csv.gz](data/physical-su3.csv.gz) retains every native summand, both adjacent dimensions and the compact multiplicities. The inverse branching calculation checks the magnetic and compact counts against each other.

| Basis through level 35 | Nonempty spaces | Adjacent rectangles | Entries |
|---|---:|---:|---:|
| Magnetic weights | 69910 | 45096 | 4394744407193 |
| Compact highest weights | 7609 | 4873 | 2399234417 |
