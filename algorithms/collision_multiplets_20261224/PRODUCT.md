# The first two orders on the same product family

[Result](README.md) · [Polynomial extension](ORIGIN.md) · [Earlier cubic calculation](../su3_lower_20261224/DIRECT.md) · [Every simple algebra](TRANSFER.md)

Take the [published simple-block primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary) $O_m$ at excitation $m\ge1$. Its length and total flavour degree are $7+2m$ and $12+6m$. On the simple factor write $s$ for half the fundamental trace of the first scalar squared. The odd translations $L_i$ append index $i$ with the exterior sign and give zero on a repeat. The graviton is $w=L_3L_2s=(w_2)^1$.

## The extra terms at positive excitation

At $m>1$ one must not assume that $sO_m$ belongs to the completed threshold sector. We need only the first differential here. Each class
$$
 sO_m,\quad (L_2s)O_m,\quad (L_3s)O_m
$$
has length $9+2m$ and total flavour degree $14+6m+\eta$ with $\eta=0,1$. In the [complete derivative-free block basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md), a component of excitation $m'$, with $r$ gravitons and $i$ translations, satisfies
$$
 m'+r=m+1,\qquad
 12+6m'+4r+i=14+6m+\eta,\qquad
 2r=4+i-\eta .
$$
Since $0\le i\le3$, necessarily $r\ge2$. Thus all three classes are killed by $d_1$ by the [first-differential theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md), also after multiplication by completed products. The same theorem kills $w^2 O_m$. The [second-differential theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) detects $d_2[w^2 O_m]$ at every $m\ge1$.

## Products on one wall

In $SU(3)$ use the [degree-five dressing](../su3_lower_20261224/DIRECT.md#a-smaller-dressing) $D_5$ and length $l=5$. For the other rank-two cases choose one orbit $\mathcal O$ of hyperplanes and use
$$
 D=L_3L_2\Delta_{\mathcal O}(x_1),\qquad
 \Delta_{\mathcal O}=\prod_{\substack{\beta\in\mathcal O^+\\\mathrm{positive\ representatives}}}\beta^2
$$
of length $l=4$ or $6$. The product on the Cartan means its unique invariant extension. Denote either dressing by $D$. In the reference coordinates of [the two-wall calculation](../root_collision_20261224/RANK_TWO.md#explicit-product-directions) or the three-colour calculation, restriction to the selected block gives
$$
 D=c\,t^{l-2}w\pmod{(s,L_2s,L_3s)},\qquad
 c=\begin{cases}
 9 & SU(3),\\
 16,\ 16 & SO(5),Sp(2)\ \text{on their two orbits},\\
 4,\ 324 & G_2\ \text{on its two orbits}.
 \end{cases}
$$
All coefficients of the discarded factors are products of completed scalar translates and free central letters. When retaining **only undifferentiated scalar** spectators, each surviving term of $D$ has simple length at least two. Its simple-length-two part is exactly the displayed leading term. This follows by restricting the scalar polynomial to $t,s$ before translating. The degree-five formula has the same property by direct expansion.

Let $V$ be any [polynomial lift](ORIGIN.md) of $t^{k-2(l-2)}O_m$, zero on the other wall when present, and put $U=D^2 V$. The first image of $U$ vanishes by the above calculation and injectivity on the first image. Extracting the maximal central scalar degree in the indicated restriction gives the following block classes.
$$
\begin{array}{c|c|c}
 \text{source}&\text{retained coefficient with spectators}&
 \text{first nonzero differential}\\ \hline
 V&t^{k-2(l-2)}O_m&d_1\\
 DV&c\,t^{k-(l-2)}wO_m&d_1\\
 U&c^2t^k w^2 O_m&d_2
\end{array}
$$
The first two detections use the zero- and one-graviton parts of the published first theorem. The last one uses the full second target modulo all first images. Free central coefficients commute with all block differentials by connected colour. The [filtered restriction](../centralizer_20261222/RANK.md) induces ordinary substitution on the first page and its induced map on the second. The displayed nonzero block images therefore imply nonzero images in the original relative theory.

## Direct contribution and numerical detector

For the undressed primary $O_m$ the excess of its total flavour degree over twice its length is $2m-2$. Each derivative-free letter other than the field strength $f=x_{123}$ has at most two indices. At $m\ge2$ every nonzero representative of this simple-block coefficient must therefore contain $f$. At $m=1$ the [top exterior argument](../su3_lower_20261224/DIRECT.md#why-it-is-nonzero-on-every-displayed-product) gives the same conclusion. Extracting the specified coefficient from $V$ cannot create an $f$ from an input without one.

The coefficient of $f$ in $D$ is pairing with a generically regular Lie algebra element by the [explicit three-colour gradient](../su3_lower_20261224/DIRECT.md#why-it-is-nonzero-on-every-displayed-product) or the [orbit gradient](../root_collision_20261224/TRANSFER.md#closure-on-the-product-representatives). On the component with the double-plus ghost and double-minus field strength the ordered action on three copies of a field strength in direction $H$ has cubic symbol $-4R_H^3$ under the invariant pairing, where $R_H A=[A,H]$. The derivative of this symbol is injective at such a regular $H$ with real root values up to common scale. The [cubic argument](../su3_lower_20261224/DIRECT.md#why-it-is-nonzero-on-every-displayed-product) applies to the square of that linear factor times the nonconstant highest $f$-degree part of $V$. Consequently for **every** $X$ with $Q_0X=-Q_1U$,
$$
 Q_0Q_2U=-Q_1^2 U\ne0,\qquad
 Q_0Q_1 X=Q_1^2 U,\qquad
 Q_0(Q_2U+Q_1X)=0 .
$$
This necessity of $Q_2$ is proved for the factored representatives. The nonzero page differential is unchanged under all leading boundary replacements. Necessity on each separate representative does not follow from this invariance.

For $U$ the [transported functional](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours) uses the [published rows at excitation $m$](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md#four-input-coefficients) on the $t^k$ coefficient. If the inherited form on the simple block is $a$ times fundamental trace, then
$$
 \Lambda Q_2 U=0,\qquad
 \Lambda Q_1 X=
 \frac{8c^2}{a^2}\,122880\cdot4^m
 m^2(m+1)(m+2)(m+3)(2m+1)(2m+5).
$$
Indeed the rows have the same two identities for every $m$, and require at least three differentiated output letters in the second equation. The direct term produces just two. The factor eight and sign are those of the native comparison and the odd triple translation. For a lift with coefficient one use $c^2=1$ in the detector alone.

## Two different orders in a single weight

For $SU(3)$ at $m=2,k=19$ the undressed class uses $t^{13}O_2$. In fundamental trace the three steps are
$$
\begin{array}{c|c|c}
 j & \text{source}&\text{first nonzero differential}\\ \hline
 74&(21,8,8;0,0)_{24}&d_1\\
 88&(26,9,9;0,0)_{29}&d_1\\
 102&(31,10,10;0,0)_{34}&d_2
\end{array}
$$
The last target is $(29,8,8;2,2)_{33}$ and $\Lambda Q_1X=13759414272000$. The first row coincides with the weight of the [level-74 second lift](../su3_lower_20261224/README.md), which restricts to $t^{11}w^2O_1$. The two inputs differ. At each step the two first differentials and the delayed second differential give tests at distinct levels.

More generally replace $(m,k)$ of the two-graviton source by $(m+1,k+2(l-1))$ in the undressed construction. Its charges and length coincide with the preceding dressed source. The new undressed class lifts at first order. The bounds in [the extension table](ORIGIN.md) are preserved under this replacement, also when the initial $SU(3)$ source uses the shorter bound. Thus the overlap continues at every excitation.
