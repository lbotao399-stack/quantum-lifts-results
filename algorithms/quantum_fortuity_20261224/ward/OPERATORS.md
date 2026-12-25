# Four explicit states from lower operators

[Result](README.md) · [Separated matrix elements](PHYSICAL.md) · [Exact word identities](contour.py) · [Second partner](partner.py)

Use the [rational trace columns](../CUBIC.md#the-operator). The scalars $X,Y,Z$ have trace-dual fermions $A,B,C$ respectively. Every occurrence of a dual carries the factor $i$ in converting a column to the original operator. In particular the column `XAA` is $-\operatorname{Tr}(XAA)$ physically. A space separates two traces with the indicated order. Let $\mathsf C$ act by graded transpose. A pair of flavour subscripts other than $YZ$ means a cyclic rotation, acting also on the duals.

## The product

Use the following inputs. $M_{XX;Y}$ is the positive-transpose average of `6 XYXB` minus `XX YB` plus `6 XXYB` minus `6 XY XB`, as in the [two anomaly equations](../massey/ANOMALY.md#the-two-boundaries).

| Column | Expression in rational trace coordinates |
|---|---|
| $V$ of [the product test](../MATCHING.md#the-denominator-and-the-extra-product) | `3 YC ZZ` $+$ `4 YZ ZC` $-$ `4 YZ YB` $-$ `3 YY ZB` $+$ `12 YYZB` $-$ `12 YZZC` |
| $V_{YZ}$ | $(1+\mathsf C)V$ |
| $K_{YZ}$ | $\operatorname{Tr}([X,A][Y,Z])$ |
| $D$ | $2(M_{XX;Z}-M_{XX;Y})$ |
| $W$ | `XBY` $-$ `XYB` |
| $U_X$ | `XAA` |

The first three inputs $V_{YZ},K_{YZ},D$ are even under $\mathsf C$ and odd under exchange of $Y,Z$ and their duals. $U_X,W$ are odd under $\mathsf C$.

In the following formulas $(V_{YZ},\,\cdot\,)$ denotes the coefficient of the free first-descendant integral with the common matter residue removed. The same rule holds for any of the one-dual columns in the first position. It is an **even** derivation on the second operator. Each scalar is replaced by the traceless derivative of the first operator with respect to its dual, and each dual by the negative traceless derivative with respect to its scalar. For a matrix $f$ its traceless part is $f-\tfrac14\operatorname{Tr}(f)1$. Cutting a trace at a letter leaves the word following the cut in cyclic order. A spectator trace must be moved with its fermion sign.

One check evaluates $(V_{XY},U_Y)$ by differentiating the first argument instead. In this order act on $V_{XY}$ by the **odd** derivation
$$
 Y\longmapsto[B,Y],\qquad B\longmapsto B^2
$$
and kill the other letters. Indeed, cutting the two $B$ slots of `YBB` gives $BY-YB$ and cutting $Y$ gives $B^2$. Both are traceless by graded cyclicity. Moving the odd derivative past earlier fermions gives the indicated relative sign. The [two implementations](contour.py) agree for all 27 choices of the three input types, three rotations and three $U$'s.

Let $F$ be the first column of `five()` in [the level-14 calculation](../singlets.py). At the level of words, before using any relation,
$$
 G=(1-\mathsf C)F=(V_{XY},U_Y)+8\operatorname{Tr}(XY)U_Y .
$$
This is a twelve-term column. The [original exceptional product](../MATCHING.md#the-denominator-and-the-extra-product) is exactly
$$
 x=\frac12\sum_{\substack{\sigma\in S_3\\\text{flavour permutations}}}
 \sigma\left(V_{YZ}W-2G\operatorname{Tr}(YZ)\right).
$$
The sum uses all six permutations. Since $\operatorname{Tr}(YZ)$ is exchange-even, one may replace $W$ by its exchange-odd part and $G$ by its exchange-even part. This is important for choosing protected inputs.

## Two nested integrals

In the order used in the [rank tests](CHECKS.md), the three additional columns are
$$
\begin{aligned}
 a&=\sum_{\substack{\sigma\in S_3\\\text{flavour permutations}}}
 \sigma\big(K_{XY},(V_{YZ},U_Y)\big),\\
 b&=\sum_{\substack{\sigma\in S_3\\\text{flavour permutations}}}
 \sigma\big(K_{YZ},(D,U_X)\big),\\
 c&=\sum_{\substack{\sigma\in S_3\\\text{flavour permutations}}}
 \sigma\big(V_{XY},(V_{YZ},U_Y)\big).
\end{aligned}
$$
Here $a,b,c$ label columns, unrelated to ghost or gauge letters. The three sums have 387, 576 and 369 terms respectively. They have no dots, seven letters, negative $\mathsf C$ and perturbative phase $(1,1,1)$, just like the 156 terms of $x$.

Write $T_{\rm s}$ and $M$ for the [symmetric single-trace sums](../MATCHING.md#every-second-pair-at-the-specified-charges), and $R$ for the sum of the **three** cyclic placements of $-\operatorname{Tr}(X^2 A X A)\operatorname{Tr}(YZ)$ in physical variables. In the undotted projection modulo the full rank image,
$$
 7[x]=240[M]+144[T_{\rm s}]-588[R].
$$
Removing proper products as well gives
$$
 [a]=-48[T_{\rm s}],\qquad 3[a]+[b]=-192[R].
$$
The two classes on the right extend through first order and have independent second obstructions in this last quotient. The raw $a,b$ already fail extension at tree level. It is the freedom to change them by products that delays the failure. The class of $c$ is the third independent direction and remains outside even when tree extension suffices.

## The missing partner of the product

For the [six ordered target expressions](../MATCHING.md#every-second-pair-at-the-specified-charges) in the table there, take the symmetric flavour sum of
$$
\begin{aligned}
 z_{\rm seed}={}&40P\operatorname{Tr}(YZ)+360T\operatorname{Tr}(YZ)
 +640A(S,XYZ)-128B(S,XYZ)\\
 &-192B(S(X),YZ)+2112A(S(XY),Z).
\end{aligned}
$$
Denote this sum by $z$. The two-argument $A,B$ here place the derivative on the second and first factor respectively. $S=\operatorname{Tr}(L_-L_+)$ uses the two differentiated ghosts $L_\pm=\partial_{+\dot\pm}c$. The sum uses all six permutations even on the first two terms.

There is a universal tree ancestor of $x$ for which the second output is exactly $z$, in units of [the nonzero factor](../RELATION.md#how-to-check-the-matrices) $c_1^2/c_0$. Its class is fixed modulo first images since evaluation is injective on the ten undotted universal tree classes in this sector. As an independent computation, the coefficients of $M,T_{\rm s},R$ above give the row
$$
\begin{aligned}
\frac17\Big[
 &240(13/2,21/2,56/3,8/3,-8,52)\\
 &+144(2,0,0,-32/3,4,16)-588(8/3,0,0,0,0,0)\Big]\\
 &=(40,360,640,-128,-192,2112).
\end{aligned}
$$
The coefficient $8/3$ uses three cyclic terms against six symmetric terms. The [direct solve](CHECKS.md#fixing-the-ancestor) fixes the finite leading class and the output without using the decomposition into $M,T_{\rm s},R$.
