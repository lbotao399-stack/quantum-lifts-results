# The orthogonal spectrum at level 34

[Counts](README.md) · [Open ranks](open34.txt) · [First ranks](states34.txt) · [Raw elimination](matrices34.txt) · [Products](MARKED.md) · [Physical hypotheses](WEAK.md)

Use the [relative page rule](../../so9_sp4_33_20261221/FIRST.md), the [endpoint resolution](../../so11_window_20261220/RESOLUTION.md) and the [local elimination argument](../../so9_window_20261221/RANKS.md#saturation). The universal trace complex is $C$ and its nine-colour ideal of identities is $I$. The transposed Taylor diagram $t$ has degree $d=|t|$. Write $A=1,B=2,\ldots$ for row lengths and use the letter number $Y$ as a subscript. The least level is $2d+|t_{>3}|$ with $t_4\le2$.

Of the 92 new diagrams, 59 have degree at most sixteen and use the [earlier exact calculation](../../so9_window_20261221/README.md). The missing 33 have degree seventeen and at most three rows. With ten marked edges the dominance condition is $Y-10\le7<10$. All dimensions in the next sections are multiplicities before flavour and dotted weights.

## The cut on the identity dual

Let $p$ count odd ends and $q$ count the excess of slots over letters on the positive closed hooks. Thus $Y=17-p-q$. On open paths and scalar circles alone, [the two character calculations](matrices34.py) and the endpoint bases give 1,685,363 coordinates. In each field cancel unit pairs of the cut preserving $q$. The [Pieri calculation](open34.py) tensors the remaining modules with the closed hooks. For a base of degree at least ten there are just seven additional slots. The single hooks have shapes $(k,1)$ and $(k,1,1)$ for even $k\ge2$. The only pairs are $BA,BA$ and $BA,BAA$. The first pair is exterior, with components $(4,1,1),(3,2,1),(3,3)$. This yields

| $p$ | $q=0$ | $q=1$ | $q=2$ | $q=3$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1,598 | 15 | 78 |
| 1 | 1,685 | 25 | 564 | 0 |
| 2 | 2 | 904 | 5 | 0 |
| 3 | 358 | 4 | 10 | 0 |
| 4 | 0 | 0 | 0 | 0 |
| 5 | 1 | 0 | 0 | 0 |

First use the [one-hook cut](../../so11_window_20261220/OPERATIONS.md#one-exterior-pair) from $(1,1)$ to $(3,0)$. Three more pivots come from leaving a spectator hook in the cut of $ECC\cdot BA\cdot BA$. The [exchange test](spectator.cpp) projects the two odd factors by one minus interchange. Its component through $EED$ is nonzero at $GFD,GEE,FFE$. The projection of $ECC\cdot BA$ onto the four open coordinates of $EED$ starts with $101$ and $-47$ in the two fields. The second cut below acts on $ECC\cdot DAA$. There is also one pivot at $FFE$ from $(3,1)$ to $(5,0)$.

| Diagram | Open at $15\to14$ | Spectator | Additional open column | $13\to12$ |
|---|---:|---:|---:|---:|
| $GGC$ | 1 | 0 | 0 | 0 |
| $GFD$ | 3 | 1 | 0 | 0 |
| $GEE$ | 2 | 1 | 0 | 0 |
| $HED$ | 5 | 0 | 1 | 0 |
| $HFC$ | 3 | 0 | 0 | 0 |
| $IDD$ | 2 | 0 | 0 | 0 |
| $JDC$ | 1 | 0 | 0 | 0 |
| $IEC$ | 3 | 0 | 0 | 0 |
| $FFE$ | 0 | 1 | 0 | 1 |

After these cancellations the sum is $5\,250-2(24+1)=5\,200$. These are upper bounds on the **classical** identity cohomology. We next show they are attained.

## Why the sixth column at HED is a boundary

Use the [path notation and signed substitution](../../so11_window_20261220/OPERATIONS.md#one-exterior-pair). Put $X=PW$ for the open series with its final skew contraction. Let $\sigma$ be the diagonal sign on the initial endpoint, $+1$ for the two even and $-1$ for the two odd entries. A subscript $v$ on $X$ means differentiation at the common slot $x$ in direction $v$. Thus $X_x$ is its Euler derivative. The entry of $X$ between endpoints of parities $i,j$ has parity $1+i+j$ modulo two. Write $D=\mu+\delta$ for joining plus cutting on the dual resolution.

Apply the odd substitution $y\mapsto y\wedge z$ on slots, extended by the derivation law, and correct it by the even word homotopy $H$ as in the linked calculation. The corrected operation $R_z=\rho_z-DH+HD$ anticommutes with $D$. The terms with both new marks on the same side of a cut cancel. Summing the two orders across a cut gives
$$
 R_z X=-\tfrac12\sigma[X_x,X_z],\qquad
 R_z X_v=-\tfrac12\sigma\big([X_v+X_{xv},X_z]+[X_x,X_{zv}]\big).
$$
Here brackets are ordinary matrix commutators. In the second formula $X_{xv}$ is the mixed second derivative, with the first direction held fixed. The separate $X_v$ differentiates the direction $x$. On two factors
$$
 R_z(X_v X_w)=(R_z X_v)X_w-\sigma X_v\sigma (R_z X_w).
$$
Use normalized alternation in $v,w,z$, denoted by $\operatorname{Alt}$, and write $[x^n]$ for extraction under common scalar dilation. For a circle of $k$ letters the corrected one-pair hook has cut
$$
 f(v,w)=[x^{k-1}]\tfrac12\operatorname{tr}\big(\sigma(X_vX_w-X_wX_v)\big).
$$
In $\operatorname{Alt}R_z f(v,w)$ all mixed $X_{zv},X_{zw}$ terms vanish. The ordinary trace of these three factors is cyclic. Moving the first factor past the other two costs the sign $(-1)^{(1+i+j)(i+j)}=1$. With $\mathcal E$ the Euler derivative on functions of $x$ we obtain
$$
\begin{aligned}
 \operatorname{Alt}R_z f
 &=-\tfrac12[x^{k-1}]\operatorname{Alt}\operatorname{tr}
 \big([(\mathcal E+1)X_v,X_z]X_w-X_v[(\mathcal E+1)X_w,X_z]\big)\\
 &=2[x^{k-1}]\operatorname{Alt}\operatorname{tr}
 \big(((\mathcal E+1)X_v)X_w X_z\big)\\
 &=\frac{2(k+2)}3[x^{k-1}]\operatorname{Alt}\operatorname{tr}(X_vX_wX_z).
\end{aligned}
$$
The last equality distributes the Euler derivative over the three cyclic positions. The left side is the negative differential of the alternated substitution on the corrected hook. Apply this operation on the **circle alone** and only then multiply by the closed $ECC$ base. This proves that the triple trace is a boundary. It belongs to the symmetric open model, whose inclusion is a comparison isomorphism also after reduction in either field. The coefficient is four for $k=4$.

[second.cpp](second.cpp) uses the alternating three-strip and the horizontal three-strip of the hook $(4,1,1)$. Only its overall nonzero scalar is dropped. The final skew contraction has no endpoint parity sign since the trace is ordinary. The code both appends all paths in forward order and pulls the final contraction back on the 32 dual rows. It checks equality, the traceless condition and closure modulo the scalar shift on the full 22 word types. The joint projection with the one-hook cuts has the following minors. The determinants are of the listed centered **integer representatives**, not reconstructions of a common rational number.

| Field | One-hook rank in the field | Joint rank | Determinant | Residue |
|---:|---:|---:|---:|---:|
| 251 | 5 | 6 | $-4\,701\,116\,062\,836$ | 232 |
| 239 | 5 | 6 | $-6\,099\,281\,944\,746$ | 236 |

The joint six unit cancellations give the bounds $32+63+38+5-6=132$ at length fourteen and $6+4-6=4$ at fifteen. This uses no characteristic-zero upper bound on the isolated one-hook rank from its modular zeros. There is no loop parameter in this calculation.

## Reaching the even bounds

The computations are over the rationals localized at a tested prime. All symmetric-group denominators, endpoint homotopies and spin denominators here are units. Use the [previous saturation proof](../../so9_window_20261221/RANKS.md#saturation) before increasing degree. In the lower degree the residual total differential vanishes after the proven cancellations. Any remaining coordinate lifts to a cycle on undoing them. A cancelled target lifts by its actual boundary. Thus a zero-hook representative used modulo the prime can be lifted without requiring its rational lift to have only zero hooks. At degree sixteen the extra kernel of restriction to $I$ has no shape with at most one box below row three. These are the only parents required for the exterior-pair substitution here.

* At lengths sixteen and fourteen apply the exterior-pair substitution to those degree-sixteen dual restrictions. At length sixteen the joint ranks reach all 1,598 one-hook and 1,685 open directions. At fourteen they reach all 904 one-hook directions and the 358 open directions with the displayed one-hook boundaries adjoined. In the joint test first project the one-hook part. On its kernel solve its exact part by the preserving section and subtract the cut of the preimage before projecting onto open paths. This is the [boundary correction](../../so11_window_20261220/OPERATIONS.md#projection-and-removal-of-a-boundary). Quotienting by the additional unit pivots preserves surjectivity onto the remaining rows.
* At fourteen and $q=3$ use the length-ten scalar bases with $BA$ and $BAA$. For $q=2$ one closed hook leaves a degree-eleven or degree-thirteen base with $p=1$. Marking this hook leaves at most one closed excess. Two hooks require a degree-eleven base and two copies of $BA$. For all eleven such bases the [nonquadratic test](matrices34.txt) attains the open row using a quartic hook with scalar factors. Leaving that quartic and one quadratic unmarked would leave only $14-4-2=8$ letters for ten marks. Thus the two unmarked quadratic factors supply the exterior square with no contamination at the same excess. Taking the higher-excess projections first gives all surviving directions.
* At twelve the only open row at $(5,0)$ is cancelled at $FFE$. The ten remaining coordinates are $(3,2)$ and use exactly one $BAA$. The bases and outputs are
$$
\begin{array}{c|l}
 EEC&FFE,\ GFD\\
 GCC&HED,\ IDD\\
 GEA&HFC,\ HGB,\ IFB\\
 ICA&JDC,\ JEB,\ KDB .
\end{array}
$$
  Use the base with $BA$ first. The seventeen possible three-row parents in [the table](open34.txt) have no open row at $p=5$ after the preserving cancellations. A drop into the one-hook row would need a base with nine letters for ten marks. Thus these projections lift by the earlier result. The [dual Taylor lowering](../../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) raises $BA$ to $BAA$ with contraction and reinsertion coefficient $2(2+2)=8$. Acting on the base cannot leave a second positive hook since its length is ten. Open corrections contribute at most one closed excess. Projecting the raising and contraction on the closed hook gives all ten required components.

The dual restrictions are cycles. It remains to force the odd bounds to rule out any further cancellations into the even rows.

## First images forcing the odd bounds

The two [orthogonal first lines](../../so9_sp4_window_20261221/FIRST.md#two-degree-eleven-sources-of-length-ten) at $DBBB_{10}$ and $BBBBB_{10}$ have coefficients $-84,-30$. All products used below are products of these first images with closed hooks or their simultaneous translations. By the derivation identity they are first images; their preimages are actual products too. The two elementary lines lie in the stable span.

1. At length ten take every vertical extension of the two nonrow lines. At twelve [arrows12.py](arrows12.py) uses the [two rational recursions](../../so9_sp4_window_20261221/FIRST.md#propagation-to-excess-two) through four steps. Every intermediate shape leading to a tested output is retained. These give 3 and 104 new arrow multiplicities. In particular $FFE,GEE,GFD,HED$ contribute $1,3,2,2$ at length twelve, forcing all eight new degree-seventeen odd bounds at thirteen.
2. At sixteen the [sextic test](../../so9_odd_20261222/length16/RANKS.md#the-product-line) gives one image at $JBBB$ from $KCC$. This attains the unique length-seventeen bound.
3. At fourteen use the [known three paired-hook images](../../so9_odd_20261222/RANKS.md#completing-the-first-ranks) at $FECB$ and the one image at $EDBBB$. The vertical extensions of the earlier first-image space give one at $HDBB$ and two at $ICBB$. Indeed the space is invariant under translation and its lowering. Subtract its smaller nonrow vertical strips in order of degree and add the strips contained in each target. The two new tests follow.

For one positive hook use the [one-hook functional and independent contraction](../../so9_sp4_33_20261221/FIRST.md#length-fourteen). The restriction of these dual columns attains the whole ideal dimension in each row. On the kernel evaluate products with the first lines, then include total translations. All ranks in the final column are rational lower bounds.

| Target | Columns | Restriction | Products | With translations |
|---|---:|---:|---:|---:|
| $ECCBB$ | 16 | 5 | 1 | 1 |
| $EDBBAA$ | 28 | 7 | 1 | 1 |
| $FCBBAA$ | 38 | 7 | 3 | 3 |
| $FCBBB$ | 25 | 15 | 3 | 4 |
| $GBBBAA$ | 34 | 5 | 3 | 4 |
| $GBBBB$ | 14 | 9 | 2 | 4 |

For two hooks use the [paired calculation](../../so9_odd_20261222/RANKS.md#two-translated-quadratics) on the four additional targets. The [evaluation rows](evaluation.hpp) retain the product of the first line with two $BA$ hooks, a translation of $DBBB$ or $FBBB$ times one hook, and two translations of $HBBB$. In the last row of operations the added slots occupy **different** circles. Moving the first added slot past the second block and alternating the two orders gives the contribution of the two translations. Terms on one circle are invisible to the paired duals. Both orders are checked before antisymmetrization.

Remove the two-unmarked-hook restriction first, take the kernel on the one-hook rows and subtract the cut of their exact preimage. Write $Z$ for the remaining open restriction with drop columns appended. The augmented matrix adds the evaluations, zero on those drop columns. In each field the open rank equals the full open row count.

| Target | One-hook rows | Drop rank | Rank of $Z$ | Augmented | Extra single hooks | Total first rank |
|---|---:|---:|---:|---:|---:|---:|
| $HCCB$ | 37 | 0 | 30 | 34 | 2 | 6 |
| $GDCB$ | 79 | 3 | 51 | 53 | 2 | 4 |
| $GEBB$ | 63 | 0 | 40 | 41 | 0 | 1 |
| $EEDB$ | 26 | 2 | 14 | 15 | 0 | 1 |

At $HCCB$ and $GDCB$ there is one more product each from $DBBB\cdot DAA$ and $FBBB\cdot BAA$. For each take a scalar dual pairing with its indicated first image and annihilating the scalar restriction. The $FBBB$ functional is tested by deleting the quadratic back to $DBBB$. Both hook multiplicities are one. Leaving this single hook unmarked gives zero restriction. Its marked terms lie in the open rows and can be cancelled using the full rank of $Z$. Paired duals vanish on these two single hooks. Thus both evaluations add independent pivots. In the full matrix the restriction rank is known from the [degree-sixteen computation](../../so9_window_20261221/RANKS.md). This justifies using the augmented minors over the rationals, even if an intermediate elimination was performed only in a residue field.

The length-fourteen first ranks from the degree-seventeen sources $JDC,IEC,IDD,HFC,HED,GFD,FFE$ are $2,1,6,1,4,3,1$. They force $18$ dimensions at length fifteen. For each odd bound the connecting map from a finite preimage outside stable classes injects its quotient into the next identity cohomology. The image lower bounds therefore force every odd bound shape by shape. The residual differential is zero. Dual restriction reaches all even coordinates and the exact sequence of $I\to C\to C/I$ gives
$$
\begin{array}{c|rrrrrr}
Y&12&13&14&15&16&17\\ \hline
\dim H^Y(I)\text{ summed over the 33 shapes}&10&8&1\,880&18&3\,283&1 .
\end{array}
$$
At even $Y$ subtract $\dim H^Y(I)$ from the universal dimension and add $\dim H^{Y+1}(I)$. At odd $Y$ the finite group vanishes on these 33 shapes.

## Remaining maps

[states34.py](states34.py) compares every rank with the source outside stable classes and the full classical target minus its four-plane rank. At $FDDB_{12}$ the source has fifteen outside copies. The surviving $FCCB_{12}$ has a nonzero vertical translate there by the lowering identity. This reduces the source ceiling to fourteen. The first ranks exhaust all the resulting bounds. All incoming first images are stable by their construction.

For order $r$ the [only possible Taylor destination](../../so9_sp4_33_20261221/FIRST.md) at length $Y+1-r$ subtracts $r$ from the first three rows and inserts $r$ twos after them, requiring $t_3\ge r+2$. Universal products are closed. The only orthogonal possibility on the remaining quotient for $r\ge2$ is
$$
 FDDB_{12}\longrightarrow DBBBBB_{11},\qquad \dim E_2(DBBBBB_{11})=0 .
$$
Here $E_2$ is cohomology after the first differential. On the other side the whole list coincides with the [independent symplectic calculation](../../so9_odd_20261222/symplectic/README.md#all-state-shifts). Thus no higher state rank is required or allowed in this range. No symplectic dimension was used as an upper bound on an orthogonal rank.
