# How far does the level-32 class extend?

[Rank criterion](RANK.md) · [Radial comparison](PHYSICAL.md) · [Old product calculation](../so9_sp4_marked_20261221/README.md) · [New product tests](hook.cpp) · [Minors](receipt.txt)

In the [ordered relative theory](RANK.md), at every charge with $j\le33$,
$$
 \operatorname{im}\big(H_{\rm fr}(SO(11))\xrightarrow{\mathcal R} H_{\rm fr}(SO(9))\big)
 =M_{SO(9)} .
$$
Here $\mathcal R$ is corrected restriction with the free scalar and all other free jets set to zero. Thus **one step in rank suffices**. Even allowing *all* surviving $SO(11)$ states gives 118,847,807 unit columns, 23 columns of order two and 986 free cokernel directions. There is no column of order one. The 23 directions require a double pole already at the first step.

## Which classes must be checked?

The [complete nine-colour first maps](../so9_sp4_33_20261221/FIRST.md) and [product orders](../so9_sp4_marked_20261221/REMAINDERS.md) give the following input. In a transposed Taylor diagram the letters $A,B,C,\ldots$ stand for row lengths $1,2,3,\ldots$ and the subscript is the number $Y$ of field letters. After state torsion is removed, the only reduced classes outside the leading product span have length twelve. Their types are
$$
 FCCB,\ GCCB,\ FDCB,\ FCCBA,\ GCCAA,\ DCCBB\ (2),\ CCCBBA .
$$
Each unnumbered type occurs once. Only $DCCBB$ and $CCCBBA$ receive a second-order product, one copy each. The old calculation addresses stable inputs. For adjacent restriction we must also exclude eleven-colour states that fail to extend further.

On the [eleven-colour classical table](../so11_window_20261220/README.md) there is no odd-length cohomology in this window. At even lengths only twelve and fourteen have any excess over stable classes. [The table check](hook.py) includes all rows with $2|t|+|t_{>3}|\le33$, where $|t|$ counts boxes and $|t_{>3}|$ counts boxes below the first three rows. This is precisely the test for a diagram to have a component in the window.

## Every length-twelve excess at eleven colours is removed

At Taylor degree thirteen the complete excess consists of one copy each of $GCC,EEC,ECCB$. The [determinant current](../orthogonal_current_20261220/PAIR.md#current-residue) gives the first two arrows in the following table. The coefficients refer to its ordered mixed-path output before projection to a nonzero test.

| Input | Output | Coefficient |
|---|---|---:|
| $GCC_{12}$ | $FBBB_{12}$ | $(11-13+1)3\cdot4\cdot9=-108$ |
| $EEC_{12}$ | $DDBB_{12}$ | $(11-13+1)3\cdot6\cdot7=-126$ |
| $ECCB_{12}$ | $DBBBB_{12}$ | $3\cdot4\cdot7(11-8-2-1-1/2)=-42$ |

For the last row take the [same Pfaffian and odd-trace primitive](../so9_sp4_window_20261221/FIRST.md#two-degree-eleven-sources-of-length-ten) in eleven colours. In the scalar auxiliary matrix $U$ let $G$ be the Gram matrix of its rows. Use the marker differential for $G_{11}\det(U)^3$ and one derivative in $t$, the mixed path of the two first dotted jets. Its Pfaffian degree $11+1=12$ exceeds eleven and its letter count is thirteen. The [Hessian](../orthogonal_descent_20261219/FIRST.md#root-sum-and-the-mixed-path-coefficient) on the generating Pfaffian $P$ supplies $\det U(P_{vt}-P_t-tP_{tt}/2)$ at $v=1$, where $v$ marks the identity. Removing $\det U$ costs the factor $3\cdot4\cdot7$. After the extra derivative the residual $v$ degree is $11-8-2=1$. This gives the last coefficient.

On the maximal trace profile use the matrix $T$ of quadratic traces on five ordinary polarized labels. The first three are scalar labels. The final two polarize the two dotted species with their exterior signs. The scalar factor from the remaining differential for $G_{11}\det(U)^2$ on the quadratic exponential is a nonzero multiple of $T_{11}\det T_{1:3,1:3}$. Indeed the linear changes of the three labels give the highest polynomial of weight $(4,2,2)$, of multiplicity one on symmetric matrices. Nonvanishing follows at the identity after a complex change to Euclidean auxiliary form, by pairing the Gaussian with the nonnegative polynomial $G_{11}\det(U)^2$ there. Equivalently the pairing is a positive factorial sum after the common sign and determinant of the change of variables are removed. The dotted factor supplies $\det T_{4:5,4:5}$. Pair with $T_{11}\det T$. Every common monomial has the same sign in both polynomials, since it has no cross-block entries. This detects $DBBBB$. The [same four-label test](../orthogonal_current_20261220/PAIR.md#descent-to-finite-colour) detects the first two rows. At all three outputs the stable image has its full dimension, respectively $5,3,2$. This proof uses the components on the indicated diagrams, without assuming that a weight with dotted entries contains only one diagram.

All three images have minimal Taylor degree at length twelve. The [translation and lowering identity](../su_windows_20261220/PROOF.md#taylor-lowering) on a nonrow gives one independent copy for each allowed vertical strip, also on a direct sum of three such inputs. The first map intertwines translations. The $12+12+8$ resulting source copies exhaust the excess, checked separately at each type. Thus every leading eleven-colour survivor of length twelve is represented by a stable column modulo the incoming images.

## Two copies at each of $FEE_{14},EEEA_{14}$

Each type has two classical copies outside stable classes, since $62-60=43-41=2$. The two outgoing orders needed here are
$$
\begin{array}{c|cc}
 &d_1&d_3\\ \hline
 FEE_{14} & EDDB_{14}& CBBBBB_{12}\\
 EEEA_{14}& DDDBA_{14}& BBBBBBA_{12}.
\end{array}
$$

First multiply the $EEC$ source by the once-translated quadratic trace. Its first map is the product of the nonzero $DDBB$ image with the quadratic hook $(2,1)$, since the first map is a derivation on classical cohomology. We test the product on **every** stable $DDBB$ vector. The three profiles are six quadratic traces, four quadratics with one quartic, and two quadratics with two quartics. Each contributes one coordinate. At each output the hook occurs once over this parent.

In [hook.cpp](hook.cpp) remove a vertical pair of slots from the output and add back one slot in every possible position. Apply the [exterior-pair operation](../so11_window_20261220/OPERATIONS.md#one-exterior-pair) to the stable scalar duals of that diagram. At length fourteen restrict the resulting duals to the open and closed parts of the twelve-endpoint identity complex. The only possible closed part has one quadratic hook and remaining shape $DDD$, verified against the complete identity dimensions. Keep also the three values on the products, obtained by taking the coefficient of the same hook on the unrestricted dual. Every evaluated dual is tested for closure. Its restriction vanishes on the identity cohomology precisely on the kernel of the first rows, by the [endpoint comparison](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles).

| Output | Columns | Identity rank | With three product rows | Joint minors at 251, 239 |
|---|---:|---:|---:|---|
| $EDDB$ | 25 | 6 | 9 | 117, 50 |
| $DDDBA$ | 13 | 3 | 6 | 78, 106 |

The restriction ranks exhaust the rational identity dimensions. A maximal minor is a unit over the rationals localized at each test prime, so the kernel lifts. The increments of three then prove injectivity on the three input coordinates. [hook.py](hook.py) chooses columns in reverse order and expands their determinants by integer cofactors independently of the compiled elimination. This proves at least one first pair in each row.

Next use the [eleven-colour third map](../orthogonal_mixed_20261220/README.md#five-pure-first-hits) with coefficient $8640$ to the sixth power of the quadratic gaugino trace. This is the $EEE_{14}\to BBBBBB_{12}$ multiplicity map by the [Taylor shift rule](../n4_d2_20261219/WARD.md). Translate once to the two possible diagrams. The two target projections are nonzero by the nonrow identity. At $CBBBBB$ and $BBBBBBA$ no earlier incoming map kills the projections. Their first predecessors $DCCBB$ and $CCCBBA$ at eleven colours are entirely stable. A second predecessor would have odd length thirteen. The targets themselves have closed marked lifts. The translated chains therefore have nonzero third maps. A source lost before the third page could not have a nonzero third image there. Since the first and third maps each remove at least one of two excess copies and the stable columns have closed lifts, both ranks are exactly one. This argument needs no assumption on the fate of other length-fourteen types.

## The order-two part of restriction

We give the intertwining argument since ordinary restriction already fails at the cochain level. For a reverse shear inserting flavour $i$, choose the separating background in a different flavour. This is allowed by [independence of the direction](../centralizer_20261222/RANK.md#two-independent-scalar-directions). The linear part $z^+\partial_{\theta_i}$ kills that background and the [two-input correction](../n4_d2_20261219/WARD.md) has a dotted derivative on its output. Thus the shear intertwines translation by the background. The defect against the shifted map $R_t$ is closed in the map differential. It is zero on pure centralizer lists, since the correction carries a single bracket of the tests. It intertwines constant-ghost contraction in the graded sense. It is annihilated by the weighted odd sum in the remaining third flavour. For the linear term the labels are distinct. For the correction its two flavour differences include this third one, so its input and output weighted sums agree. These are precisely the three hypotheses of the [charged contraction](../centralizer_20261222/CHAIN.md#which-kernels-contract). Its length bound holds since the correction consumes two letters and supplies one. This gives a homotopy to zero. The forward shear works with the linear term alone. Taking the constant term and deleting the free factor proves both intertwining properties on cohomology. Compact covariance follows from direction independence and the ordered kernels.

Consider the restriction into $H_{\rm fr}(SO(9))/M_{SO(9)}$. It vanishes on regular marked columns. Modulo $\hbar$, the only excess eleven-colour inputs left have length fourteen and all excess outputs have length twelve. Thus the map starts at least at order one. At order one the relevant length would be thirteen and the target is zero there. Homogeneous elimination here uses length plus loop order, including the subtraction of saturated incoming pivots. It follows that the image lies in $\hbar^2(H_{\rm fr}/M)$.

Pass to the quotient of this latter space by $\hbar^3(H_{\rm fr}/M)$. The map now factors through the source reduction. The target is the reduced quotient by **all** divided products, since the only positive product orders are two. Both reductions intertwine the leading Taylor actions by the preceding argument and [the marked Ward identities](../so7_sp3_window_20261221/MOMENTS.md). The [same highest-component calculation as for a second remainder](../so9_sp4_33_20261221/PRODUCTS.md#mixed-relations) subtracts two from each of the first three transposed rows and inserts two rows of size two below them. Among the seven target types only $DCCBB,CCCBBA$ have these two rows. Their required inputs are exactly $FEE,EEEA$ just excluded. The use of complete Taylor modules before the level cutoff is legitimate since the minimum levels in this shift agree.

The image therefore lies in $\hbar^3(H_{\rm fr}/M)$. At higher orders the possible reduced output length is at most eleven. There is no such excess. Equivalently choose homogeneous generators of the quotient by lifting its length-twelve reduction. A series of total length fourteen supported on these generators can only have coefficient order two. This proves zero in the quotient. Conversely every marked recipe restricts from the identical recipe one rank higher.

## The double zero

In the native $(6,5,5;0,0)_{14}$ highest component at $j=32$, the finite trace relation of type $FEE$ has a second remainder through
$$
 FEE_{14}\longrightarrow EDDB_{13}\longrightarrow DCCBB_{12}.
$$
Write $P=P_0+\hbar P_1+\hbar^2P_2+\cdots$ for the combination of marked products. For the two successive finite primitives $K,L$,
$$
 P_0=Q_0K,\quad P_1-Q_1K=Q_0L,\quad
 \left.\frac{P-\mathbf Q(K+\hbar L)}{\hbar^2}\right|_{\hbar=0}
 =P_2-Q_2K-Q_1L .
$$
This last cochain has weight $(4,3,3;2,2)_{12}$ and $(E;R_1,R_2,R_3;J_L,J_R)=(15;5,4,4;1,0)$. There are $17-6-1=10$ survivors of this type and $14-6=8$ leading marked copies. Exactly one of the two remaining directions is recovered. On the [full intermediate solve](../so9_sp4_marked_20261221/REMAINDERS.md#projection-and-exact-rank-tests) a secondary entry is $29$ modulo 251 and $36$ modulo 239, and the rational upper bound is one. For $EEEA$ the entries are $61$ and $44$. All four were rebuilt from the matrices.

The direct $Q_2$ on the **identity** $A_0$ vanishes by the five-slot bound. The nonzero connecting vector is $-[Q_1 A_1]$ for $Q_0A_1=-Q_1A_0$. This does not drop the $Q_2K$ term in the finite cochain formula. The second-order effect is a zero of the product on surviving states. There is no $d_2$ state pair here. In the full compact block the same distinction gives $681-(678+1)=2$ directions outside the image.
