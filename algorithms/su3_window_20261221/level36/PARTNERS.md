# Transfer through a nonzero first differential

Use the [classical ranks](RANKS.md) and [the lower levels](../level35/PARTNERS.md). For the ordered relative supercharge use the [formal hypotheses](../RANKS.md#formal-differentials). For the physical charge $Q=Q^4_-$ use separately the [current and radial hypotheses](../../su3_d1_20261221/PHYSICAL.md), [operator Ward identities](../PHYSICAL.md) and, at instanton charge one, the [microscopic assumptions](../../instanton_current_20261220/INSERTION.md#physical-inputs-and-chirality).

## All incident pairs

At the compact top of a transposed diagram $t$, let $p,l$ count the twos and ones below the third row. The dotted degrees are $p+l,p$, the three flavour degrees are the first three row lengths, and twice the left spin is $d-Y$ for Taylor degree $d$ and length $Y$. An adjacent output has the same sign $C$, the same shifted internal charges, the same dotted spin, and one less unit of twice the left spin. The [compact quotient](../PHYSICAL.md#all-physical-partner-shifts) gives
$$
t'=(t_1-r,t_2-r,t_3-r,2^{p+r},1^l),\qquad
Y'=Y+1-r,\qquad -p\le r\le t_3-2 .
$$
Here $r$ is the common change of both dotted degrees. In the ordered relative complex $r$ equals the positive differential order. A general physical coefficient can also have zero or negative $r$.

[partners.py](partners.py) independently matches the four conserved compact labels and adjacent left spin of every signed source and destination. Outside the stable image at level 36 there are 34 source copies in 27 positions. The [102 physical shifts](data/partners.csv) include 47 nonempty targets. Among the 46 positive shifts there are 22 nonempty targets. This count precedes the first differential.

For the first test the leading image has zero restriction to diagonal jets by the [formal image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) or by the [physical separated-insertion proof](../PHYSICAL.md#two-separated-insertions), respectively. The same assertions apply **after** removing the first pair as proved below. The following list exhausts all 14 failures of injectivity of the initial target restriction. Each target entry is its dimension minus its diagonal rank, displayed before subtraction.

| $t,Y,C$ | $r$ | $t',Y'$ | Target test | Source test |
|---|---:|---|---:|---|
| DDDBB, 9, $-$ | $-1$ | EEEB, 11 | $11-9$ | DCCBB translated |
| DDDBB, 9, $-$ | 1 | CCCBBB, 9 | $28-27$ | DCCBB translated |
| EDCBB, 9, $-$ | $-1$ | FEDB, 11 | $130-129$ | DCCBB translated |
| EDCBB, 9, $-$ | 1 | DCBBBB, 9 | $79-78$ | DCCBB translated |
| EEEB, 10, $-$ | 0 | EEEB, 11 | $11-9$ | EDDB translated |
| EEEB, 10, $-$ | 2 | CCCBBB, 9 | $28-27$ | EDDB translated |
| FEDB, 10, $-$ | 0 | FEDB, 11 | $130-129$ | EDDB translated |
| FEDB, 10, $-$ | 2 | DCBBBB, 9 | $79-78$ | EDDB translated |
| FFF, 11, $-$ | 1 | EEEB, 11 | $11-9$ | Rank one |
| FFF, 11, $-$ | 3 | CCCBBB, 9 | $28-27$ | Removed at order one |
| GDDAA, 10, $-$ | 0 | GDDAA, 11 | $227-226$ | GDD translated |
| GDDAA, 10, $-$ | 2 | EBBBBAA, 9 | $165-164$ | GDD translated |
| HEE, 11, $+$ | 1 | GDDB, 11 | $3-0$ | HDD and HED translated |
| HEE, 12, $-$ | 1 | GDDB, 12 | $1-0$ | GED times quadratic |

All translations here have lower-level parents. For the product in the last row the closed-column calculation is $8521-8520=1$. Its two factors are lower-level survivors. For the relative charge use their closed quantum product. For the physical charge insert the two separately renormalized factors at distinct points inside the radial sphere. Both are closed by the lower-level result. The bra of $Q^\dagger w$ annihilates this insertion for every graph state $w$. At the free end the required energy selects the ordinary product, since no free contraction of these letters has support at separated points. This is precisely the [product Ward test](../../su3_primary_20261220/WARD.md#two-separated-ward-tests), now including a factor outside the stable image.

The current at order $g_{\rm YM}^2$ has only shift one on classical cohomology and equals $-iQ_1/(32\pi^2)$ there. For shift one all nonempty possibilities occur in the table. The [singlet calculation](../../su3_d1_20261221/README.md) gives dimensions $2\to11$ and rank one at FFF to EEEB. The stable source line is the kernel. The image lies inside the two-dimensional diagonal kernel in the stable target. Thus the only pair has weights and signed native dimensions
$$
\begin{array}{c|c|r|r}
(n_+,n_-;\theta_1,\theta_2,\theta_3)&(Y,C)&H(Q_0)&H(d_1)\\ \hline
(0,0;6,6,6)&(11,-)&201&200\\
(1,1;5,5,5)&(11,-)&24891&24890
\end{array}
$$
The diagram multiplicities on the two compact singlets become one and ten. The other same-weight columns have been retained.

## Why the test descends

On the relative first cohomology the restriction is well defined because the first image restricts to zero. The closed scalar generators, their translates and products stay closed. An image already killed at order one contributes zero in the quotient. For the remaining sources the first later obstruction restricts to zero by the same [localization argument](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The centralizer identity descends to cohomology. At a first nonzero later order the leading action therefore intertwines translations and compact rotations. Every lower-level action vanishes. In particular taking derivatives of the lower-order corrections does not create a new obstruction on a translated class.

For the physical argument start with the [regular invariant graph](../PHYSICAL.md#complete-harmonic-spaces) over the simultaneous classical kernel. Its physical charge starts at power two in $g_{\rm YM}$. Divide the graph charge by $g_{\rm YM}^2$ for the next graph equation. At zero coupling its positive Laplacian has just the [one recombining pair](../../su3_d1_20261221/PHYSICAL.md) off its kernel. The complement of the pair is the kernel of the first map and its radial adjoint. With harmonic columns first, use the blocks $A,B,C,D$ of this divided Laplacian. Here $C$ is a matrix block. Solve
$$
C+DZ=Z(A+BZ),\qquad Z(0)=0 .
$$
At each order $D(0)$ is invertible on the removed pair. The graph and its orthogonal complement are invariant under the physical charge and its adjoint. On the surviving graph use the induced radial form $H$ and the transport $F(0)=1,\ 2HF'=-H'F$ of the earlier prescription. These are regular power series. This construction fixes the operator mixing without a pole at the removed eigenvalue.

The first putative nonzero coefficient on this smaller graph annihilates the leading orthogonal projections of the separated products. Indeed the ket and bra on the smaller graph have leading terms perpendicular to the pair. Thus in the free pairing with each product only its surviving projection enters. This gives all stable sources modulo the removed image as well as the GED product. For the translation argument, the old first map commutes in the graded sense with the leading centralizer action. The same holds for its adjoint by closure of the centralizer under adjoints. The orthogonal projection onto survivors therefore commutes with this action between adjacent levels. Equivalently, a commuting current from below lands on the smaller graph because the lower-level perturbative charge and its adjoint vanish there. A reverse current kills the first residual image into the compact top test by the same identity. No hypothesis about survival above 36 is needed.

Finally, suppose this first residual image has a nonzero diagonal component. Multiply the harmonic input by all separated products of $\operatorname{Tr}(X^2)$ and $\operatorname{Tr}(X^3)$ of added degree $6m$, where $X$ is the first scalar. The $m+1$ choices have exponents $3i,2(m-i)$ with $0\le i\le m$. The leading image multiplied by these monomials has $m+1$ independent columns by restriction. For the output bras at the higher level use the **original** graph over classical harmonic states. Commuting the charge to those bras gives the uniform rank bound of [the large-charge calculation](../../su3_primary_20261220/WARD.md#a-uniform-bound-at-large-r_1). The higher-level graph need not have zero charge. This contradicts the growing rank. Restriction on the smaller graph is independent of the choice of representative since the removed image has zero restriction. The table now excludes every first residual map. This proves perturbative survival off the pair under the specified physical assumptions.

## Corrected second differential

For each remaining classical source $O_0$ with $Q_0O_1=-Q_1O_0$,
$$
d_2[O_0]=[Q_2O_0+Q_1O_1],\qquad
[Q_2O_0+Q_1(O_1+Z)]-[Q_2O_0+Q_1O_1]=d_1[Z],\quad Q_0Z=0 .
$$
The right side is zero in $H(d_1)$. This takes the quotient by every homogeneous first correction. The sixteen nonempty second-order targets on the remaining extra sources have 22 input copies. For EEEB, FEDB and GDDAA at length ten use the three translations in the table. For the other thirteen use injectivity, with target ranks in [the shift file](data/partners.csv). All second differentials in this window vanish. In particular the removed FFF line is never tested as a surviving third-order source.

For an ordered native row the incoming order cannot exceed $\min(n_+,n_-)$ and the outgoing order cannot exceed $\min(\theta_1,\theta_2,\theta_3,Y)$. These follow from the three lost flavours, two gained dots and positive output length per induced order with $Y'=Y+1-r$. [fates.py](fates.py) records these bounds and both ranks for all 438928 rows. Since $j$ is conserved, there is no uncounted partner from higher level.

## Physical charge one

On the surviving graph the perturbative current vanishes. Apply the [microscopic insertion](../../instanton_current_20261220/INSERTION.md#evaluating-the-sum) in the above regular perturbative frame. For current correlator $M$, radial form $G$ and charge $Q$ the charge-one insertion always includes the inverse-form term
$$
(G^{(0)})^{-1}\big(M^{(1)}-G^{(1)}Q^{(0)}\big).
$$
Parentheses here denote instanton order. Terms from the change of perturbative frame are included in the ket connection $A^{(0)}$. Terms with $Q^{(0)}$ on either exterior side vanish between harmonic states. At charge one no second charge-one insertion is possible. With complex coupling $\tau$, transferred matrix $d$ and residual current coefficient $c^{(0)}$ the [Ward equation](../../instanton_current_20261220/README.md#the-charge-one-equation) is
$$
(2\pi i+\partial_\tau)d
=d A_{\rm in}^{(0)}-A_{\rm out}^{(0)}d+c^{(0)}d .
$$
The derivative on a perturbative Laurent coefficient raises degree by two in $g_{\rm YM}$. A regular graph change contributes a connection starting at least at this degree, as do the microscopic perturbative connection and current coefficient. Thus the lowest possible logarithmic polynomial $P$ satisfies $2\pi iP=0$. Every entry vanishes. The adjoint gives the conjugate orientation. Each kernel is the whole input and each cokernel the whole output.

[fates.py](fates.py) subtracts one copy from each of the two signed weights and independently subtracts the compact singlets from both original magnetic and highest-weight tables. The two expansions agree. The adjacent magnetic spaces at the pair change from $140089,295016$ to $140088,295015$, and their compact highest multiplicities from $831,1248$ to $830,1247$.

| Surviving basis through 36 | Nonempty spaces | Adjacent rectangles | Entries |
|---|---:|---:|---:|
| Magnetic | 79825 | 52141 | 10163268215581 |
| Compact highest | 8736 | 5681 | 5015924340 |

The [physical file](data/physical-su3.csv.gz) keeps both neighbours and all native summands. Together with [$SU(4)$ through 28](../PHYSICAL.md#charge-one) and the [two exceptional channels](../../exceptional_partners_20261220/README.md), these give the specified charge-one window under the stated assumptions. The broader perturbative prerequisite L-D10 is separate.
