# The two finite-colour relations

[Three endpoints](README.md) · [Short columns](../short_pairs.py) · [Colour calculation](konishi.py) · [Explicit corrections](contacts.py) · [Doublets](SPIN.md)

The physical reason to look at these particular operators comes from the generalized Konishi anomaly. A cubic change of the scalar matrices can preserve the superpotential by a trace identity at four colours. The Jacobian of that change acting on the two gaugino slots can still be nonzero. This gives a supercharge preimage of a product that is protected at larger rank.

## Matrix derivative

Use the [trace-dual convention](../CUBIC.md#the-operator). The scalar fields $X,Y,Z$ have dual fermions $A,B,C$. Each uninterrupted word in a rational column denotes one trace, spaces separate traces and each dual fermion carries the original factor $i$. Write $D_0,D_1$ for the tree and triangle after removing their common factors $c_0,c_1$ respectively. With the phase understood, the rational variation of a trace $A f$ for a scalar matrix polynomial $f$ is
$$
 D_0\operatorname{Tr}(A f)
 =\operatorname{Tr}\!\left[\left(X^2-\frac{\operatorname{Tr}X^2}{N}1\right) f\right] .
$$
Here $N$ is the number of colours. This is the variation of $\operatorname{Tr}X^3/3$ by the traceless part of $f$.

Let $f'_X$ denote its matrix derivative on traceless variations with the output projected to the traceless part. Write $\operatorname{ad}L_\pm$ for the matrices of the adjoint action, with the odd coefficients of $L_\pm$ in the written order. In the same columns
$$
 D_1\operatorname{Tr}(A f)=
 \operatorname{Tr}_{\rm ad}\!\left[
 (\operatorname{ad}L_-\operatorname{ad}L_+
 -\operatorname{ad}L_+\operatorname{ad}L_-) f'_X
 \right].
$$
This is the [two-slot kernel](../CUBIC.md#what-makes-it-closed). With one dual and all jets undifferentiated only a matched scalar and dual can contribute. The two positions on each colour line have opposite signs. For $L_-=\eta P,L_+=\xi R$ with odd coefficients $\eta,\xi$ and even matrices $P,R$, the coefficient of $\eta\xi$ acting on a test matrix $U$ is
$$
 [P,[R,U]]+[R,[P,U]]
 =(PR+RP)U+U(PR+RP)-2(PUR+RUP).
$$
It kills the identity and has traceless output. One can therefore take the endomorphism trace on all matrices. When the differentiated scalar is in the trace of $A$ the derivative has the form $U\mapsto M U N'$ for two spectator words $M,N'$. The endomorphism trace is $\operatorname{Tr}M\operatorname{Tr}N'$. A derivative on another trace gives $U\mapsto M\operatorname{Tr}(N'U)$ with trace $\operatorname{Tr}(M N')$. These are the two colour contractions, including the relative coefficient of the terms joining two traces. For $f=X$ the result is $4N S$.

[The independent implementation](konishi.py) builds these two traces directly. All 135 four-letter columns with five scalar slots agree with the [ordered triangle](../triangle.py) at each of $N=4,5,8$.

## The two boundaries

Use $t_{XY}=\operatorname{Tr}(XY)$ and $t_X=t_{XX}$. The other flavours follow by permutation. Let $G_\pm^X=\operatorname{Tr}(X L_\pm)$ with $L_\pm=\partial_\pm c$, $\partial_\pm=\partial_{+\dot\pm}$. Project all columns in this section to positive charge conjugation by averaging with graded transpose, including a minus sign on each ghost. The following table gives the columns before averaging.

| Column | Rational word polynomial |
|---|---|
| $W_X$ | `12 XXXA` $-$ `7 XX XA` |
| $M_{XX;Y}$ | `6 XYXB` $-$ `XX YB` $+$ `6 XXYB` $-$ `6 XY XB` |
| $D_{XY}$ | `4 XY XA` $+$ `3 XX YA` $-$ `12 XXYA` |
| $D_{XX}$ | $-W_X$ |

The semicolon in $M_{XX;Y}$ separates the chosen third field from the two entries to be polarized. For $M_{XY;Z}$ take half the linear coefficient in $s$ of $M_{X+sY,X+sY;Z}$. When there is a choice of third field either is allowed in the two relations below.

To see tree closure introduce the four-colour Cayley–Hamilton identity tested on a traceless matrix $B'$,
$$
 C(M;B')=\operatorname{Tr}\!\left[B'\!\left(M^4-\tfrac12\operatorname{Tr}(M^2)M^2
                                    -\tfrac13\operatorname{Tr}(M^3)M\right)\right].
$$
The split gives the following equalities in words before imposing the identities. Write $[s]$ for the coefficient of $s$.
$$
\begin{aligned}
 D_0 W_X&=12 C(X;X),&
 D_0 M_{XX;Y}&=3[s]C(Y+sX;X),\\
 D_0 D_{XY}&=-12 C(X;Y),&
 D_0\operatorname{Tr}(XYXA-XXYA)&=0.
\end{aligned}
$$
They all vanish at four colours. For the two independent targets the one-loop matrix derivative gives, in tree cohomology,
$$
\begin{aligned}
 [D_1 W_X]&=-16[t_X S]-48[G_-^X G_+^X],\\
 [D_1 M_{XX;Y}]&=8[t_X S]-24[G_-^X G_+^X].
\end{aligned}
$$
Consequently the combination cancelling the gaugino-scalar pairs differs from the one cancelling $t_X S$. The columns $L_{XX},L_{XY}$ below are indexed by scalar pairs, distinct from the ghost jets $L_\pm$. Write $L_J=L_{XY}$ for $J=t_{XY}$, including repeated flavours. For distinct $X,Y,Z$ take
$$
\begin{aligned}
 L_{XX}&=2 M_{XX;Y}-W_X,& H_{XX}&=2 M_{XX;Y}+W_X,\\
 L_{XY}&=2 M_{XY;Z}+D_{XY},&
 H_{XY}&=4 M_{XY;Z}+D_{XY}-12\operatorname{Tr}(XYXA-XXYA).
\end{aligned}
$$
The transpose projection and the rational phases apply throughout. With a hat denoting the leading column plus its first correction multiplied by $\hbar c_1/c_0$, the **full** equations at four colours are
$$
\begin{aligned}
 \mathbf Q\widehat L_{XY}&=32\hbar c_1\, t_{XY}S,\\
 \mathbf Q\widehat H_{XY}&=-48\hbar c_1\,(G_-^X G_+^Y+G_-^Y G_+^X).
\end{aligned}
$$
These equations include $X=Y$. Exchanging $X,Y$ in a mixed primitive can change it by a closed column. The resulting ambiguity in the secondary class is a product of survivors.

For explicit corrections append signs to letters for divided dotted derivatives. Thus `L+-` denotes $\partial_+\partial_-c$, and `L++` denotes $\partial_+^2c/2$. Apply positive transpose and right-spin-zero projection to the following coefficients.

| Leading term | Word order | Coefficients |
|---|---|---|
| $L_{XX}$ | `XXL+-`, `XX-L+`, `AL-L+` | $-44,8,96$ |
| $H_{XX}$ | same | $92,-104,-288$ |
| $L_{XY}$ | `XY-L+`, `XL-Y+`, `XY+L-`, `XL+Y-` | $-2,-2,2,2$ |
| $H_{XY}$ | same | $-14,-14,14,14$ |

For instance $D_1L_{XX}+D_0 L_{XX}^{(1)}=32t_X S$ already in words. Each first correction has two scalar slots and has zero triangle. The direct term at order two would need six slots. [All ordered flavour choices](contacts.py) pass these identities.

## At every larger colour dimension

The two endpoint products in the equations are closed in words. Their output has two scalar slots, one of each dot and four letters. An incoming term must be the split of a three-letter input there or the triangle on a tree cycle with five slots and four letters. A second-order input would need negative dotted degrees. There is no finite identity on the output at four or more colours. The earlier split output has five letters and admits identities precisely at four in this range.

| Flavours | Earlier inputs | First rank at four | Gain of both targets at four | Gain before identities at every $N\ge5$ |
|---|---:|---:|---:|---:|
| Repeated | 16 | 2 | 0 | 2 |
| Distinct | 19 | 3 | 0 | 2 |

Both targets have rank two modulo the split alone. For the last column use the [weighted trace basis](../COLOURS.md#why-the-ranks-stabilize). The tree kernel is fixed and the triangle is affine in $1/N^2$. Adjoin **both** images of that kernel at colour parameters four and eight, before identities. Together they have rank zero for repeated flavours and one for distinct flavours modulo the split. The two target columns have equal trace number, hence change by a common nonzero scalar. Their joint gain is two even against this larger image. This proves nonvanishing for every $N\ge5$, and at parameter four before identities. The resulting trace relations at four colours are therefore genuine information about the interactions at that rank.
