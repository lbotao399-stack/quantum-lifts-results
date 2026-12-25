# Why the quantum quotient is the traceless flavour orbit

[Statement](README.md) · [Operators and conventions](OPERATOR.md) · [Coefficient tests](general.py) · [Independent checks](checks12.py)

Fix the negative transpose sign and right spin zero at level twelve. We use the [ordered grading](../LEIGH.md#counting-the-full-spin-sector), including the complete space of corrections, and the [regular trace comparison](../TRACE.md). The proof applies to every symmetric cubic $\bar W$.

## The only obstruction in the identities

Write $\Theta$ for the scalar slots, $p$ for the number of derivatives of each dotted sign, and $Y$ for the number of letters in a word. Scalars, duals, the gauge antifield and the ghost have $1,2,3,0$ slots. At level twelve,
$$
 \Theta=6-3p,\qquad 2J_L=6-Y-p.
$$
The source has $Y+p=5$ and its image has $Y+p=6$.

| $p$ | Source | Output |
|---|---|---|
| 0 | Four scalars and one dual | Six scalars |
| 1 | Three scalars with one derivative and one ghost jet, or a scalar, a dual and two ghost jets | Three scalars and two ghost jets |
| 2 | No negative-sign singlet | No negative-sign singlet |

The last row contains only differentiated ghosts. In lengths three and four the negative-sign magnetic-zero dimensions are one and one. Each maps injectively by spin raising, as [checked directly](checks12.py). On the first row the two spectators in a direct second action cost at least two slots. Thus only $D_0,D_1$ enter. In particular there is no second induced equation left over on this sector.

No trace identity occurs at length at most four. At length five the sole omitted partition for four colours is $(1^5)$. Its identity is even under reversal. The intrinsic signs in the length-five source and output multiply to $+1$, including the two ghosts in the dotted output. The reversal of odd slots includes their reordering sign. Thus there is no identity on the source or on the dotted output.

At length six the omitted partitions are $(1^6)$ and $(2,1^4)$. By [Schur–Weyl decomposition](../INDEX.md#counting-the-colour-invariants) each contributes its endomorphism space with transpose exchanging the two factors. The first is even. The second representation is the sign times the standard representation of $S_6$, so its odd part is the exterior square of the standard representation, of shape $(4,1,1)$. Removing scalar colour summands can only subtract lower-degree identities, all even. With three scalar flavours the missing odd space is therefore
$$
 \mathbb S_{(4,1,1)}\mathbb C^3
 =\det\otimes\operatorname{Sym}^3\mathbb C^3 .
$$
Its ten independent columns are exactly the polarizations of [the characteristic equation $\Phi$](OPERATOR.md#the-scalar-identity). At five colours the only omitted six-letter partition is the sign, so these ten are independent in all larger dimensions.

Lift a four-colour cycle to the same words before identities at colour parameter four. Its differential is a unique $\Phi(f)$ on the undotted output, up to the common tree factor. Changing the representative by a boundary adds a universal boundary to the lift, since the source has no identities. Hence $f$ is well defined. In particular, no later dotted correction can change $f$.

## The two cubic traces

Write $v$ for the undotted part of the lift. The length-two trace with a dual, times a scalar trace of length three, has the unique form
$$
 H J_M,\qquad H=\operatorname{Tr}(X[Y,Z]),\qquad
 J_M=\operatorname{Tr}(\beta^i M(\gamma_i))
$$
for a flavour endomorphism $M$. This uses $\mathsf C=-1$. Other trace types cannot supply two cubic traces on applying the split. The projection removing a colour trace always produces a trace of length two. Consequently
$$
 (D_0v)_{3+3}=H(M\bar W),\qquad
 \Phi(f)_{3+3}=-\tfrac13 H f,\qquad f=-3M\bar W .
$$
Here $f$ denotes the symmetric cubic in its symmetrized trace. This proves the tree upper bound. The [explicit source](OPERATOR.md#the-source) attains it.

## The trace of the change of variables

The dotted output modulo $D_0$ has two independent coordinates. With $\tau$ interchanging dots, $P$ cycling $X,Y,Z$, and $L_\pm=\partial_{+\dot\pm}c$, take
$$
 S=\operatorname{Tr}(L_-L_+),\qquad
 T=(1-\mathsf C)(1-\tau)(1+P+P^2)\operatorname{Tr}(XYZL_-L_+).
$$
The basis is $T,HS$. Splitting a scalar derivative imposes commutation of a ghost jet with a scalar in this quotient. With one ghost jet in each trace the negative transpose projection then vanishes. With both together only the alternating cubic survives, either in their trace or separately. The split of a dual inserts a symmetric scalar pair and has zero projection on both coordinates.

Explicitly, take the sign of the scalar ordering against $X,Y,Z$, zero for repetitions, times the sign of the ghost ordering against $L_-,L_+$. Divide by 12 for a single trace and by 2 for a pure cubic trace times the ghost trace. Give weight zero to other placements. These two functionals give the identity matrix on $T,HS$. The derivative relations already have rank 26 on the 28 dotted outputs. [The calculation](general.py) checks both functionals against every cubic coefficient separately.

At colour parameter $N$ write $[D_1v]=a[T]+b[HS]$ in this tree quotient. The [matrix derivative of the generalized Konishi anomaly](../massey/ANOMALY.md#matrix-derivative) gives
$$
 N b-6a=4N^2\operatorname{tr}(M).
$$
To see the coefficients, cut the matched scalar and dual of a single trace. If they are adjacent with remaining word $R$, the two surviving types are
$$
 N\operatorname{Tr}\!\left(R(L_-L_+-L_+L_-)\right)+2S\operatorname{Tr}R .
$$
After antisymmetrization their coordinates satisfy $Nb=6a$. For a nonadjacent cut each nonempty arc contains one or two scalars and the projection vanishes. Joining different traces gives a double commutator with a ghost jet, zero modulo the derivative relations. A triangle within a three-letter trace leaves a spectator scalar bilinear and has zero projection. The remaining possibility is the triangle on $J_M$ itself, contributing $4N\operatorname{tr}(M)HS$. The sign and ratio are also [verified on all 504 unprojected inputs](checks12.py).

Since the dotted output has no finite identity, closure requires $a=b=0$. It forces $\operatorname{tr}(M)=0$. Conversely the [corrected source](OPERATOR.md#the-correction) realizes $3\Phi(L\bar W)$ for every traceless $L$. This proves equality of the obstruction image with $\Phi(\mathfrak{sl}_3\bar W)$, including cubics with a continuous stabilizer.

## Regularity in colour

It remains to show that zero obstruction suffices. Let the colour parameter vary from four to $z$ and multiply each $k$-trace coefficient by $(4/z)^k$. This conjugates the tree split by the [traceless completeness identity](../TRACE.md#a-failure-of-naive-deletion). An undotted source with zero universal variation remains tree closed. The anomaly calculation gives
$$
 a(z)=a(4),\qquad b(z)=\tfrac4z b(4)
$$
on this weighted source. Indeed only single traces contribute to $a$, with their factor of $z$. They contribute to $b$ with no closed line. The two-trace term in $b$ has one closed line. Thus the dotted residual remains exact for all $z$.

Choose a linear right inverse of the split on its image at four and transport it by the same trace weights. Apply it to the residual and restore the factor $-\hbar c_1/c_0$. Any difference from the chosen correction at four is a tree cycle and can also be transported. No next target exists. This constructs a rational family regular at four with the prescribed value. It works coefficient by coefficient over Laurent series. The tree comparison uses the same argument without the dotted residual.

Therefore the kernel of the obstruction on surviving classes is exactly the higher-colour image. An undotted obstruction cannot be removed by a pole in $\hbar$. The argument uses the family of words with the same physical charges throughout.

## Why every outside direction is primitive

A translation cannot contribute to an undotted word. Each positive-level singlet starts at level four, so any proper product uses factors of level at most eight. Even the outputs of their differentials have at most four letters. Their undotted cycles are universally closed. An undotted product has zero universal tree variation by the Leibniz rule, and positive contact terms add dotted derivatives. These statements hold on every Laurent coefficient. Thus products and translations contribute zero to the obstruction, also after division.

## Singular examples

The following are calculations at the displayed symmetric cubics. The two numbers are dimensions of the outside quotient. The [independent matrix test](general.py) computes the intersection of all variations with the ten identities before comparing to the two orbit ranks.

| Commuting cubic | Tree | Quantum |
|---|---:|---:|
| $X^3+Y^3+Z^3$ | 9 | 8 |
| $X^3+Y^3+XYZ$ | 9 | 8 |
| $X^3+Y^2Z$ | 8 | 8 |
| $XYZ+Z^3$ | 8 | 7 |
| $X^2Y+XZ^2$ | 7 | 7 |
| $XYZ$ | 7 | 6 |
| $X^3+Y^3$ | 6 | 6 |
| $X^2Y$ | 5 | 5 |
| $X^3$ | 3 | 3 |
| $0$ | 0 | 0 |

The loss is one exactly when $\bar W\notin\mathfrak{sl}_3\bar W$. For the cusp $X^3+Y^2 Z$, the traceless diagonal change with entries $(1,4,-5)$ gives $3(X^3+Y^2 Z)$. It replaces the overall scaling even though the scaling current itself is anomalous.
