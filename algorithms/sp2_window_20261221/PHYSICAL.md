# The physical pair and the remaining shifts

[Current hypotheses](../n4_current_20261221/README.md) · [Compact spaces](data/physical-compact.csv.gz) · [Magnetic spaces](data/physical-magnetic.csv.gz) · [Partner list](data/partners.csv) · [Checks](physical.txt)

Assume the [current comparison](../su3_d1_20261221/PHYSICAL.md), the finite harmonic graphs, centralizer Ward identities and separated insertions in the [weak-end argument](../so7_sp3_29_20261221/PHYSICAL.md). For energy $E$, left spin component $J_L$ and internal charges $R_i$, use $j=2(E+J_L)$ and the physical charge $Q=Q^4_-$ with
$$
2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3 .
$$
At power two in the Yang–Mills coupling $g_{\rm YM}$ the [two-input operator](../n4_current_20261221/PAIR.md) gives on classical cohomology
$$
[g_{\rm YM}^2]Q_{\rm induced}=-\frac{i}{32\pi^2}d_1,\qquad i^2=-1 .
$$
Here $d_1$ is the native first map including the common colour and Taylor factors. No modular residue is a matrix element in the free radial metric.

At level 30 the singlet has right spin zero, $R_i+J_L=5$ for each $i$, and $2J_L$ equals the Taylor degree minus the letter number.

| Type | $E$ | $J_L$ | Each $R_i$ | Taylor multiplicity | Full compact multiplicity |
|---|---:|---:|---:|---:|---:|
| $EEE_{10}$ | $25/2$ | $5/2$ | $5/2$ | 4 | 254 |
| $DDDB_{10}$ | 13 | 2 | 3 | 5 | 181 |

The [ordered rank](RANKS.md#the-first-differential) gives one positive singular value. For a nonzero free harmonic source $O_0$ perpendicular to the full first kernel use the free radial norm with the [divided-letter Wick factors](../g2_current_20261220/README.md#physical-pair). With $d_1O_0$ represented harmonically, both members have
$$
[g_{\rm YM}^4],2\{Q,Q^\dagger\}
=\frac{\|d_1O_0\|^2}{512\pi^4\|O_0\|^2}>0 .
$$
The coefficient follows from $2/32^2=1/512$. The numerical Wick norm ratio is unevaluated. At level 31 the corresponding full compact spaces have dimensions 1250 and 617. The rank is one on the multiplicity space with six magnetic components. The complete compact kernels and cokernels thus have dimensions $253,180$ and $1249,616$ respectively.

## Residual action

After removing those pairs, take a first nonzero residual coefficient. Its action on the stable generators vanishes by the protected insertion identities. The coefficient intertwines translations and lower-order closed insertions. At a compact highest weight use the [full shift argument](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts). If $t$ denotes the transposed rows and $n_-$ the number of two-box rows below the third, the shift $r$ satisfies
$$
-n_-\le r\le t_3-2,\qquad Y\longmapsto Y+1-r .
$$
For $r<0$ remove $-r$ tail rows of size two. For $r>0$ insert $r$ such rows. Subtract $r$ from each of the three upper row lengths. [physical.py](physical.py) matches all these possibilities independently at fixed $2R_i+2J_L$ and $2J_R$ with twice the left spin decreased by one. Here $J_R$ is the right spin component.

| Source modulo stable products and earlier translations | Shifts | Destinations in that order | Dimensions |
|---|---|---|---|
| $CBBB_7$ | $-1,0$ | $DCC_9,CBBB_8$ | $0,0$ |
| $CBBBB_8$ | $-2,-1,0$ | $EDD_{11},DCCB_{10},CBBBB_9$ | $0,0,0$ |
| $CCCAA_8$ | $0,1$ | $CCCAA_9,BBBBAA_8$ | $0,0$ |

The removed fourth $EEE_{10}$ class has no residual column. The [length induction](RANKS.md#rational-ranks) expresses every remaining class by these bottoms, translations and protected insertions. Taking the least level with nonzero coefficient now gives a contradiction. The residual matrix therefore vanishes on all 12,326 adjacent magnetic pairs and 1,421 adjacent compact pairs. The reconstruction checks all 20,206 nonempty magnetic and 2,343 nonempty compact spaces.

With the additional [instanton expansion and separated weak limits](../so7_sp3_window_20261221/PHYSICAL.md#nonperturbative-scope) the same argument applies to a first instanton or mixed coefficient on the residual graph. For a sequence of actual couplings it further needs spectral continuity and the normalized-limit Ward identities. No continuation from one weak end to the inverse coupling is assumed.
