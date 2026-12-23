# A quantum fortuitous triplet at level 38

[Second generator at the same level](../transfer/FIFTEEN.md)

[Classical representative and dual](../primaries/README.md) · [Four outgoing targets](verify.py) · [Execution record](receipt.txt)

Take the [ordered relative complex and protected product hypotheses](../../su_quantum_20261221/SATURATION.md#the-two-complexes) for $SU(3)$ in undeformed four-dimensional $\mathcal N=4$ super Yang–Mills. The [new lowest classical triplet](../primaries/PROOF.md) survives to every formal order and stays independent of protected products over the Laurent field in the loop parameter $\hbar$. It is one new lowest copy, with three flavour components. The argument concerns formal cohomology at the weak end.

## The four pages

Use transposed Taylor rows $A=1,B=2,\ldots$ and letter count $Y$. At $GFF=(7,6,6)$, $Y=12$, charge conjugation $+1$, the two classical copies have no dotted slots on their top. One is stable, meaning that it comes from universal traces. One is independent of **all** proper classical products and translations. The level $j=2(E+J_L)$ for energy $E$ and left spin component $J_L$ is $2(7+6+6)=38$.

No positive order can hit an undotted vector. On the page of order $r$ the [Taylor rule](../../su3_window_20261221/level36/PARTNERS.md) subtracts $r$ from the first three rows and inserts $r$ rows of length two below them. The sign is fixed and the target length is $13-r$. Thus $6-r\ge2$ and there are exactly four possible orders. These are restrictions on the induced maps. All diagrams of the inhomogeneous cochain equations are still allowed.

For each target compute full signed minor bounds on the split of the classical supercharge $Q_0$ into and out of that length. The difference gives an upper bound on the rational cohomology dimension. The diagonal column gives a lower bound from products evaluated on commuting Cartan jets in this sign.

| Order | Type | $Y$ | Cochains | Incoming | Outgoing | Difference | Diagonal |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | FEEB | 12 | 308,061 | 157,699 | 150,341 | 21 | 21 |
| 2 | EDDBB | 11 | 584,801 | 312,891 | 271,910 | 0 | 0 |
| 3 | DCCBBB | 10 | 240,951 | 133,922 | 106,914 | 115 | 115 |
| 4 | CBBBBBB | 9 | 16,847 | 9,695 | 7,151 | 1 | 0 |

The signed path construction and rational minor argument are the [ones used at the source](../primaries/PROOF.md#the-adjacent-ranks). All subdiagrams and all finite-colour multiplicities at each length are retained. In particular the zero on the second line follows from $312\,891+271\,910=584\,801$. Odd-length diagonal products have negative sign. For the first and third rows the independent diagonal evaluations attain the full upper bounds. By the [Cartan restriction theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md), the first nonzero induced image must restrict to zero. More explicitly, multiplication by a scalar discriminant power makes the class a product on the localized complex. Its differential is zero there, and the discriminant acts injectively on diagonal polynomial jets. Earlier page images already have zero diagonal. Restriction therefore remains injective on every subquotient of either indicated target obtained on the way to its page. The first, second and third maps all vanish.

## The fourth target

The top of CBBBBBB has charges $(4,4;3,2,2)$ with the two dotted counts first. The [level-36 calculation](../../su3_window_20261221/level36/RANKS.md) has one positive class $w$ at BBBBBBB of length nine and charges $(4,4;2,2,2)$. It survives every state differential. In fact it [enters the protected span after a single division](../../su_quantum_20261221/singlet/README.md). Its only one-box predecessor BBBBBBA has no cohomology at length nine.

Let $T_1$ denote the translation appending the first flavour, and $L_1$ the [lowering that commutes in the graded sense with the ordered action](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels). On this top the lowering kills $w$. The [anticommutator](../../su_windows_20261220/PROOF.md#taylor-lowering) gives
$$
L_1T_1w=(14-2)w=12w.
$$
The added flavour gives the CBBBBBB top. In particular, appending a new bottom row would require a ninth dotted slot at this degree, so that summand cannot occur. Thus the one-dimensional upper bound is attained. Since $w$ survives, the displayed equation also holds on the fourth page and $L_1$ is injective on this target.

On the source both length-twelve classes have zero lowering. The [predecessor test](../primaries/PROOF.md#the-two-translations) uses vanishing at FFF and diagonal injectivity at GFE. If $x$ is either class, commutation with the fourth differential $d_4$ gives $L_1d_4x=0$. Injectivity gives $d_4x=0$. This excludes the only non-diagonal target, independently of the division that realizes $w$ as a marked product.

## Independence after division

Every coefficient of positive order $r$ in a homogeneous product adds $r$ of **each** dotted slot relative to the initial term. Primitive subtractions obey the same slot rule. A newly gained direction in the saturation of the product image at an undotted top would require a leading relation with a negative number of both dotted slots. Equivalently project the Laurent cochains onto their undotted part. Only classical products and classical boundaries can occur there, coefficient by coefficient. The same applies to products of arbitrary regular survivors, since their undotted parts are classical cycles. Laurent scalars only change the powers of $\hbar$ attached to these coefficients.

The [second GFF dual](../primaries/data/GFF.dual.gz), lifted by the prescribed unit pivots, kills these products, all translations and all boundaries and pairs to one with the second GFF column. The lowest quantum quotient at this type consequently has multiplicity $2-1=1$. The vertical strips to GGF and GGG survive by the chain translations. Their nonzero classes modulo proper products follow by [the same lowering composites](../primaries/PROOF.md#the-two-translations). In these three tops this gives $3+3+1=7$ components of one generator and its translates. The remaining lowest GGG singlet [pairs at first order](../singlet/README.md).

## Reproduce

Run from the repository root with the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) and assertions enabled. The second command reconstructs all four signed prefixes using both primes. It checks every intermediate row against the Weyl character and computes the diagonal lower bounds separately.

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/primaries/verify.py
python3 -Bu algorithms/su_obstructions_20261223/triplet/verify.py
~~~
