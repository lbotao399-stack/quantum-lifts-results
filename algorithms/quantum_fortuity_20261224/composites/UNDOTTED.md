# Two ways to cancel the first image

[Product reductions](README.md) · [First pairs](../massey/ANOMALY.md) · [Second differential](../massey/SECOND.md) · [Exact check](undotted.py)

Use the [trace phases](../CUBIC.md#the-operator). Each word is a trace and a space separates two traces. Each matter dual $A,B,C$ paired with $X,Y,Z$, respectively, and the gauge antifield $F$ have their factor $i$ understood. Write $D_0,D_1$ for the split and triangle with common factors $c_0,c_1$ removed. Choose a distinguished scalar $Y$ and either other scalar $X$. In this notation the two odd traces and their even partner are given by the following columns.

| Column | Word polynomial |
|---|---|
| $\operatorname{Tr}(X[A,Y])$ | `XAY` $-$ `XYA` |
| $M_{J}$ | The [positive transpose column](../massey/ANOMALY.md#the-two-boundaries) $M_{HK}$ for $J=\operatorname{Tr}(HK)$ |
| $U_{XY}$ | $12($`XAXAY` $-$ `XYXAA` $+$ `XYAXA`$)-4($`XA XAY` $+$ `XYA XA`$)-3$ `XX YAA` |

In the second row $H,K$ may be any two scalars with repetition. For $H=K$ choose either other flavour as spectator. The six scalar bilinears are all used.

## Each summand pairs

The first trace is closed in words. With $C$ the [tested Cayley–Hamilton polynomial](../massey/ANOMALY.md#the-two-boundaries), direct splitting gives
$$
 D_0 U_{XY}=12 C(X;[A,Y]).
$$
This vanishes at four colours. Both $M_J$ and $U_{XY}$ have nonzero first images. In the tree cohomology of four colours their images satisfy
$$
 J[D_1 U_{XY}]=4[\operatorname{Tr}(X[A,Y]) D_1 M_J]\ne0 .
$$
Thus a first differential cancels between the two terms of
$$
 \boxed{J U_{XY}+4\operatorname{Tr}(X[A,Y])M_J.}
$$
The sign follows from moving the differential across the first odd trace. The stacked test keeps both later rows after this cancellation. Every one of these 36 columns has a finite completion.

Here is a check isolating the role of colour. Write $L_\pm=\partial_{+\dot\pm}c$ for ghost jets, $S=\operatorname{Tr}(L_-L_+)$ and $G_\pm^H=\operatorname{Tr}(H L_\pm)$. A tree cycle **before** identities representing the finite first image of $M_J$ is
$$
 -4 JS-12(G_-^H G_+^K+G_-^K G_+^H)
 +12\operatorname{Tr}\!\left((HK+KH)(L_-L_+-L_+L_-)\right).
$$
For $U_{XY}$ one such representative is
$$
 24D_1\big(\text{XAXAY}+\text{XXAYA}-\text{XYXAA}+\text{XYAXA}\big)
 -64\operatorname{Tr}(X[A,Y])S.
$$
The raw $D_1U_{XY}$ is not tree closed before imposing the identities. The two displayed representatives are. At the charges of $D_1 U_{XY}$, the rank of all classical products and derivatives after projecting to spin zero and dividing by the split and identities rises from five to six when its image is adjoined.

Multiply these representatives by the two indicated factors $4\operatorname{Tr}(X[A,Y])$ and $J$. For every choice they have rank two modulo the universal split at colour parameter four. Their images at four colours coincide with rank one. The differences before evaluation span 18 dimensions as the flavours vary. The common finite targets also span 18 dimensions. All ranks use negative charge conjugation on the composite.

## The sum reaches the second differential

Let $Z$ be the remaining flavour. The identity
$$
 \operatorname{Tr}(X[A,Y])+\operatorname{Tr}(Z[C,Y])
 =D_0\operatorname{Tr}(YF)
$$
removes the two $M_J$ terms from the **sum** in finite tree cohomology. The constituent $U_{XY}+U_{ZY}$ passes the first equation. For $O_Y$ the column `YYBYB` and $P_Y$ the [level-14 target](../FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) with $X$ replaced by $Y$, the exact second images are
$$
 d_2[U_{XY}+U_{ZY}]=128\frac{c_1^2}{c_0}[P_Y],
 \qquad d_2[O_Y]=\frac{16c_1^2}{3c_0}[P_Y]\ne0.
$$
The difference $U_{XY}+U_{ZY}-24O_Y$ therefore admits a full completion. There is no later outgoing equation for the constituent. In the undotted primitive quotient the sum of the two boxed columns is exactly $24[J O_Y]$.

There are six sums for each $Y$. The three with $Y$ in $J$ vanish in this quotient by the [product replacement](../DRESSING.md). The other nine over all $Y$ are independent. The **differences** of the boxed columns give another 18 independent directions modulo these nine. The [full intersection test](README.md#what-was-divided-out) proves that no combination of these 18 can be rewritten using only factors that pass the first equation, even allowing every other factorization.
