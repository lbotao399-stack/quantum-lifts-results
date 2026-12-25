# Second lifts with dots at levels 73 and 74

[Derivative quotient](QUOTIENT.md) · [Why the direct action is necessary](DIRECT.md) · [Weight counts](COUNTS.md) · [Registered questions](TEST.md)

In the [ordered relative complex](../su3_window_20261221/RANKS.md#formal-differentials) of undeformed four-dimensional $\mathcal N=4$ Yang–Mills, start with the [$SU(3)$ product at level 72](../su3_edge_20261224/README.md). Replacing one or two first-flavour slots by dots gives
$$
\begin{aligned}
 j=73:\quad (19,8,8;1,0)_{23}&\ \xrightarrow{\ d_2\ }\ (17,6,6;3,2)_{22},\\
 j=74:\quad (18,8,8;1,1)_{23}&\ \xrightarrow{\ d_2\ }\ (16,6,6;3,3)_{22}.
\end{aligned}
$$
The second example is a right-spin singlet. Both images are nonzero after taking the full first cohomology quotient and removing both total spacetime derivatives. **Both representatives require the direct term $Q_2$ for closure.** The entries give three flavour counts, two dotted orders and letter number $Y$ as a subscript. The level $j$ is twice the sum of the flavour counts plus three times the sum of the dotted orders.

## A second test of these two arrows

In the Levi projection let $t$ be the central first scalar along $\operatorname{diag}(1,1,-2)$ and $\lambda_\pm$ the central first ghost derivatives along the same line. Put central letters first. Let $u$ denote the simple second image of the [two-graviton class](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) with unit coefficient. The [undotted product](../su3_edge_20261224/README.md#the-input-and-the-two-images) gives $9t^{10}u$ at this scalar degree. Apply the first-flavour plus shear, or the plus shear after the minus shear. Keep exactly the indicated central letters. Since a shear preserves the slot count on each letter, these coefficients come only from the original ten scalars. With the sign from commuting an odd second differential past a shear, the two projected images are
$$
 -90t^9\lambda_+ u,\qquad 810t^8\lambda_+\lambda_- u .
$$
The [native coefficient row](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours) on $u$ is $1981808640$. After extracting the stated central monomials it gives $-178362777600$ and $1605264998400$, respectively. These pairings are before removing total derivatives. In each projection all central letters are singletons. A total derivative cannot produce a central singleton since the constant ghost is absent. It would have to be a total derivative on the simple factor, but $u$ is nonzero and killed by both adjoint lowerings as the second image of an undotted class. This also proves nonvanishing in the quotient directly.

## A balanced example with six singlets

For a flavour $i=1,2,3$ and dot $\sigma=+,-$ let $P_{\sigma\leftarrow i}$ denote the [forward shear](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). It replaces one occurrence of $i$ by $\sigma$ on the entire word, summing by the graded Leibniz rule. On a divided jet contract $i$ on the right, then increase the dotted order with coefficient one plus the old order in that direction. It raises $j$ by one.

Use the undotted flavour orbit of the specified product $F_8 V$ at 72. At each weight $(8+i_1,8+i_2,8+i_3)$ with nonnegative integers $i_1+i_2+i_3=12$ take its nonzero coefficient under common flavour polarization. For each ordered pair $i,j'$ of flavours take the coefficient $U$ with counts $(12,11,11)$ increased once at $i$ and once at $j'$. Apply $P_{+\leftarrow i}P_{-\leftarrow j'}$. These nine choices give **nine independent images** in
$$
 (12,11,11;1,1)_{23}\ \xrightarrow{\ d_2\ }\
 (10,9,9;3,3)_{22},\qquad j=74 .
$$
There are six independent right-spin singlets. Use the three equal pairs directly and for each $i<j'$ take
$$
 \big(P_{+\leftarrow i}P_{-\leftarrow j'}
      +P_{+\leftarrow j'}P_{-\leftarrow i}\big)U .
$$
The plus sign follows from anticommutation. The three other directions are the weight-zero components of spin one. In this weight the [direct-action proof](DIRECT.md) works for each of the nine indicated ordered products and for each of these six singlet representatives.

For any of those leading words $O$ and **every** correction $X$ solving the first equation, the results are
$$
 \begin{aligned}
 Q_0 O&=0,\qquad Q_0X=-Q_1 O,\\
 Q_0Q_2O&=-Q_1^2O\ne0,\qquad Q_0(Q_2O+Q_1 X)=0,\\
 d_2[O]&=[Q_2O+Q_1X]\ne0
 \quad\text{in }E_2/(T_+E_2+T_-E_2).
 \end{aligned}
$$
Here $Q_r$ are the ordered supercharge coefficients, $E_2=H(H(Q_0),d_1)$ and $T_\pm$ are the two total derivatives. The nonclosure of the isolated term is a cochain statement for the prescribed representatives. It is not asserted for arbitrary boundary changes or all linear combinations.

## Other single weights

Each row gives a lower bound for the rank on the indicated weight after removing both derivatives. Singlets are included in the rank. Order $(1,1)$ occurs already on the input.

| Group | $j$ | Source | Target | Rank at least | Right-spin singlets at least |
|---|---:|---|---|---:|---:|
| $SU(3)$ | 74 | $(12,11,11;1,1)_{23}$ | $(10,9,9;3,3)_{22}$ | 9 | 6 |
| $SU(3)$ | 78 | $(12,12,12;1,1)_{25}$ | $(10,10,10;3,3)_{24}$ | 54 | 36 |
| $SU(3)$ | 80 | $(13,12,12;1,1)_{25}$ | $(11,10,10;3,3)_{24}$ | 162 | 108 |
| $SU(3)$ | 84 | $(13,13,13;1,1)_{26}$ | $(11,11,11;3,3)_{25}$ | 162 | 108 |
| $SO(5)$ and $Sp(2)$, each | 94 | $(15,15,14;1,1)_{33}$ | $(13,13,12;3,3)_{32}$ | 18 | 12 |
| $G_2$ | 126 | $(20,20,20;1,1)_{49}$ | $(18,18,18;3,3)_{48}$ | 18 | 12 |

In the last two rows the two root lengths each give nine images. The [same direct-action proof](DIRECT.md) applies on each orbit to the displayed constructions of its nine ordered representatives and six singlets. The rows at 78, 80 and 84 use the [separation of the two graviton flavours](../collision_multiplets_20261224/FLAVOUR.md#independent-spectator-flavours). They certify the induced map.

## Across the levels

Starting solely with the 91 components at level 72, apply all six forward shears and the three odd translations. With $x$ recording the increase in level, the rank generating polynomial **on this span** in the derivative quotient is
$$
 91(1+x)^6(1+x^2)^3 .
$$
It accounts for $91\cdot64\cdot8=46592$ independent images at levels 72 through 84, including the original 91. The [proof](QUOTIENT.md) controls total derivatives from the entire second page, even those with primitives outside the family. The [level counts](COUNTS.md) include the other spectator degrees and all positive excitations. These are descendants and product components. They do not give a count of new primitive generators or a physical anomalous dimension.

## Replay

From the repository root with Python 3.11 or later, python-flint and assertions enabled, run

~~~sh
python3 -B algorithms/su3_shears_20261224/check.py
~~~

[Divided slots](slots.py) · [Two colour-rank checks](wedge.py) · [Two character calculations](characters.py) · [Input product receipt](../su3_edge_20261224/receipt.txt)
