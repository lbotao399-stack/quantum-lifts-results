# The product quotient at the compact weight $(14,12,8,0)$

[State space](README.md) · [Assumptions on ordered products](../so9_sp4_33_20261221/PRODUCTS.md) · [Earlier divisions](../so9_sp4_marked_20261221/REMAINDERS.md) · [Common relations through 33](../so9_sp4_marked_20261221/common/README.md) · [Checks](products.txt)

Identify the polarized even defining traces and simultaneous translations in the two groups. Take regular cohomology over $\mathbb Q[[\hbar]]$ modulo state torsion. The leading marked image is the image of these protected expressions after reduction modulo $\hbar$. To find the Laurent image allow division of vanishing combinations by $\hbar$. The [two Taylor operations](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) require a new image at order $r\ge1$ to go from type $t$ at letter number $Y$ to
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y-r},\qquad t_3\ge r+2 .
$$
Input and output have the same minimum level. A state obstruction has length $Y+1-r$.

## First coefficients

At $SO(9)$ the map from $H^{14}(I)$ to stable cohomology at $FECB$ is injective with rank 129. The [three incoming first images](RANKS.md) make three additional leading relations. For a closed marked product $P$ with $P_0=A_0+Q_0K$, where $A_0$ is in the trace ideal $I$, the first coefficient of $P-\mathbf QK$ obeys
$$
 Q_0(P_1-Q_1K)=-Q_1 A_0 .
$$
Here $Q_r$ denotes the coefficient of $\hbar^r$ in the relative supercharge $\mathbf Q$. The universal length-thirteen cohomology is zero. Hence the connecting image detects the whole class at $EDBBB_{13}$. On the two splits used by [marked.py](marked.py), the ranks are 33,045 and 4,499. They attain the independently determined rational ranks. The first of the eight tested rows against the first of eight columns gives $-52$ modulo 251 and $5$ modulo 239. The rank is at least one and the entire surviving target has dimension one. The three extra input relations cannot increase it.

The [symplectic minors](symplectic/README.md#two-simple-zeros) give rank two from $FECB_{14}$ to $EDBBB_{13}$. There is also a simple zero at $GFD_{14}$ with output $FECB_{13}$. Indeed translate the [simple zero at $GFC_{14}$](../so9_sp4_marked_20261221/REMAINDERS.md) with output $FEBB_{13}$. Its translate projects nontrivially to $FECB$ by the nonrow lowering identity and this is the full one-dimensional space. The unique inverse shift selects $GFD$.

At $2J_L=2$ the remaining paired comparison uses the [double zero at $FEE_{14}$](../so9_sp4_marked_20261221/REMAINDERS.md#the-second-coefficient) in the orthogonal calculation. On the symplectic side five previous simple zeros contribute at $GDBB,FEBB,FDBBA,EEBBA,EDDB$ at length thirteen. [quotient.py](quotient.py) includes every earlier diagram with the requisite compact component.

| $2J_L$ | Universal | $SO(9)$ leading | Simple | Double | $Sp(4)$ leading | Simple | Laurent rank | Relations | Outside |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3,978 | 2,847 | 1 | 1 | 2,842 | 7 | 2,849 | 1,129 | 2 |
| 3 | 7,697 | 7,158 | 0 | 0 | 7,157 | 1 | 7,158 | 539 | 1 |
| All ten | 33,146 | 30,480 | 1 | 1 | 30,474 | 8 | 30,482 | 2,664 | 3 |

For a further increase the only remaining orthogonal candidate is $FEE_{14}\to DCCBB_{12}$ at order two. Its exact rank one follows from the 29 liftable relations among 30. At $Sp(4)$ the [lowering exclusions](../so9_sp4_33_20261221/PRODUCTS.md#five-pairs-outside-every-product) dispose of $FCCB_{12}\to EBBBB_{11}$ and $FDCB_{12}\to ECBBB_{11}$. The [quartic current calculation](../so9_sp4_marked_20261221/CURRENT.md) excludes both $DCCBB_{12}$ and $FEE_{14}$ into $CBBBBB_{11}$. These are whole-module results.

## Common constant relations

Only two new inputs have Laurent rank exceeding their four-plane rank. For each of them [common.py](common.py) takes coordinates on seven planes, whose dimension equals the full universal dimension at all required inputs. It tests on four planes independently. Apply products and translations to lower common relations and include the [quartic-current action](../so9_sp4_marked_20261221/CURRENT.md). The two fields use the same two rank tests as [the earlier calculation](../so9_sp4_marked_20261221/common/README.md). The initial diagonal kernels are used where they exhaust the common relations. Neither of the two new kernels is used to generate itself.

| Input | Universal | On four planes | Laurent | Common before the quartic action at this input | Generated | Upper bound |
|---|---:|---:|---:|---:|---:|---:|
| $FECB_{14}$ | 322 | 189 | 191 | 129 | 131 | $322-191=131$ |
| $GFD_{14}$ | 403 | 302 | 303 | 100 | 100 | $403-303=100$ |

All columns lift by the earlier unit minors and the product, translation and current identities. At other new inputs the common kernels exhaust the diagonal kernels by equality of dimensions and containment. The leading reductions just found give constant relations. Indeed the [argument by successive division](../so9_sp4_marked_20261221/common/README.md#why-the-constant-relations-suffice) puts each residual of a liftable reduction in the image attained at strictly earlier orders. At the first order from even length the target length is odd, with zero leading marked image. At the second order only $GFD$ can contribute. The surviving $EDBBB$ rows of lengths ten, twelve and fourteen have leading ranks $317,106,0$. All three agree with their four-plane ranks and have no earlier gain. The residual has zero diagonal value and is therefore zero. There is no higher shift. Consequently the entire kernel of dimension 2,664 is generated by common constants over the Laurent field.

## Relative orders

Compare the lattices given by intersecting the marked Laurent image with the two regular state spaces. Send an orthogonal expression to the symplectic expression with the same coefficients. A double zero on the orthogonal side alone gives exponent $-2$ and a simple zero on the symplectic side alone gives $+1$.

Only $FEE_{14}$ and $FECB_{14}$ have gains at both ends in this compact calculation. The [two lines at $FEE$](../so9_sp4_marked_20261221/common/README.md#relative-elementary-divisors) have zero intersection. At $FECB$ the symplectic leading kernel is the entire diagonal kernel of dimension 133. It contains the orthogonal leading kernel of dimension 132. After quotienting by the 131 common constants these have dimensions two and one. One simple zero cancels in the relative comparison. Choosing a basis adapted to these subspaces gives
$$
\begin{array}{c|rrr}
\text{exponent}&-2&0&1\\ \hline
\text{multiplicity}&1&30\,474&7
\end{array}
\qquad
\operatorname{ord}_{\hbar}\det=7-2=5 .
$$
The regular comparison is singular even though the Laurent kernels coincide.

## All proper products

The [three remaining copies](products.txt) have the following leading types.

| $2J_L$ | $SO(9)$ | $Sp(4)$ |
|---:|---|---|
| 2 | $FCCB_{12},DCCBB_{12}$ | $EBBBB_{11},CBBBBB_{11}$ |
| 3 | $FDCB_{12}$ | $ECBBB_{11}$ |

The first class outside the saturated marked algebra occurs at level 30. The smallest positive level is four. Thus the only new product here would multiply the bottom copy of $FCCB_{12}$ or $EBBBB_{11}$ by a quadratic scalar. Work modulo the saturated marked image with the [two regular derivations on mixed products](../sp2_window_20261221/level32/PRODUCTS.md#products-with-a-class-outside-the-marked-subalgebra). The leading mixed lengths are fourteen and thirteen, so a first nonzero contribution to the displayed complements would require order two. The spin-three row is excluded by degree. The orthogonal target $FCCB$ has too few two-box tail rows. The other required input diagrams are
$$
\begin{array}{c|c|c}
\text{outside factor}&\text{required input}&\text{target}\\ \hline
FCCB&FEE&DCCBB\\
EBBBB&GDD&EBBBB\\
EBBBB&EDDB&CBBBBB
\end{array}
$$
None of the inputs contains its required factor. Thus the three copies survive after quotienting by all proper products and protected singles. The mixed test concerns this compact subspace. It leaves multiplication into other level-34 representations open.
