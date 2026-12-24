# Two operators with the same two-loop image

[Definition](README.md) · [New generators at level 18](BIRTH.md) · [All couplings](COLOURS.md) · [Complete flavour counts](MULTIPLETS.md) · [Direct kernel](FAN.md) · [Replay](fermat.py)

In four-dimensional $\mathcal N=1$ Leigh–Strassler theory take
$$
 \bar W=\tfrac13\operatorname{Tr}(X^3+Y^3+Z^3).
$$
This point is the [Fourier transform](RELATION.md#the-lower-bounds) of $(q,h)=(-1,1)$. There $a=2,b=0,w=1$ gives $a'=b'=0,w'=9$. A common scalar change by $9^{-1/3}$ and the inverse change on the trace duals gives the displayed interaction. The other two points $q=-1,h^3=1$ follow by phases. This is a calculation of the ordered holomorphic complex. It requires no identification of the interacting radial inner product.

The scalars admit independent cube-root phases with the dual fermions transforming inversely. First take the character of $X$, namely $(1,0,0)$ modulo three. Each multiplicity counts a right-spin multiplet once. Use the [level and letter grading](LEIGH.md#counting-the-full-spin-sector). We call an operator primitive if its class is independent of proper marked products and spacetime translations, even after allowing poles in $\hbar$. This test does not exclude every possible superconformal descendant.

## A rank step that cannot preserve products

For the differentiated ghost $L_\pm=\partial_{+\dot\pm}c$ let $S=\operatorname{Tr}(L_-L_+)$ and $G_\pm=\operatorname{Tr}(X L_\pm)$. In the geometric dictionary the physical gaugino is represented by $-L_\pm/2$. Both factors survive in each $SU(N)$ with $N\ge3$. The product has no positive corrections by its one scalar slot. Yet in cohomology at nonzero formal coupling,
$$
 \begin{array}{c|ccc}
  N&3&4&\ge5\\ \hline
  [S G_+]&\ne0&0&\ne0
 \end{array}
$$
Indeed $G_+$ has no incoming source. For $S$ the only possible positive source in the neutral character consists of $\operatorname{Tr}(XA),\operatorname{Tr}(YB),\operatorname{Tr}(ZC)$ in the [trace-dual notation](CUBIC.md#the-operator). Their three classical variations are independent cubic traces. There is no outgoing term on either factor. The product ranks follow below.

Thus a multiplicative map from four colours to three taking *each* factor to the corresponding factor, even up to a nonzero scalar, is impossible. This is a constraint on a comparison of theories. It leaves the [corrected maps in maximal Yang–Mills](RANK.md) intact. The [universal family](TRACE.md) has no difficulty here. The product is represented by the same closed expression at every colour dimension. It specializes to a boundary at one dimension.

## Why the rank-four product vanishes

The following columns use [the diagonal phases and trace pairing](CUBIC.md#the-operator). A word denotes a trace. A space separates traces. Each $A,B,C$ carries an additional factor $i$. Use $L=L_+$ here. Define three leading columns by the table, with $V_Z$ obtained from $V_Y$ by exchanging $Y,B$ with $Z,C$.

| Column | Coefficient | Words |
|---|---:|---|
| $V_X$ | $6$ | `XXAL` |
| | $-3/2$ | `XX AL` |
| | $-2$ | `XA XL` |
| $V_Y$ | $6$ | `XYBL`, `XBLY` |
| | $-6$ | `XYLB`, `XLYB`, `XY BL`, `XB YL` |
| | $2$ | `XL YB` |

For a traceless matrix $M$ take the polynomial
$$
 \operatorname{Tr}\!\left[L\left(M^4-\tfrac12\operatorname{Tr}(M^2)M^2
                               -\tfrac13\operatorname{Tr}(M^3)M\right)\right].
$$
Write $C_X$ for its value at $X$ and $C_Y,C_Z$ for its linear coefficients in $t$ at $Y+tX,Z+tX$. The three independent word identities
$$
 Q_0(V_X,V_Y,V_Z)=-6i(C_X,C_Y,C_Z)
$$
hold with projection denominator four **before** taking the colour quotient. All three right sides vanish on four by four matrices by Cayley–Hamilton. There is no four-letter identity at that dimension. A change by an incoming boundary has zero classical variation in universal words. Thus no nonzero combination of the three leading classes extends in colour.

For the correction write $L_{pm}=\partial_+^p\partial_-^m c/(p!m!)$ with $\partial_\pm=\partial_{+\dot\pm}$. Use the following columns in the rational matrices.
$$
\begin{aligned}
 V_X^{(1)}&=\operatorname{Tr}\!\left[X(48L_-L_{20}+15L_+L_{11}+39L_{11}L_+)\right],\\
 V_Y^{(1)}=V_Z^{(1)}&=12\operatorname{Tr}\!\left[X(L_{11}L_++L_+L_{11})\right].
\end{aligned}
$$
If a definite spin is desired project the correction to spin one-half. At magnetic weight $1/2$ the projector is $1-J_-J_+/3$ for the dotted lowering and raising operators $J_-,J_+$. The residual is already of spin one-half. With the original tree and triangle factors $c_0,c_1$ of [the trace calculation](RELATION.md#how-to-check-the-matrices), the full evaluation at four colours is
$$
 \mathbf Q\left[(V_X,V_Y,V_Z)+
       \hbar\frac{c_1}{c_0}(V_X^{(1)},V_Y^{(1)},V_Z^{(1)})\right]
       =\hbar c_1(-8,16,16)\,SG_+ .
$$
No higher shift exists. The bracket of $SG_+$ is killed by exactly one power of $\hbar$, since it is nonzero classically. The two independent kernels have leading columns
$$
 V_Y-V_Z,\qquad 4V_X+V_Y+V_Z.
$$
They are primitive. Products at length four require two length-two factors, and a translation requires a scalar parent on this row. Their closures hold before any five-letter identity. All positive terms increase the minus count. The first kernel is the direction selected by [the earlier polynomial](CUBIC.md) modulo universal rows. Indeed its varied tensor $C_Y-C_Z$ in the original variables becomes odd under exchanging the two new variables $Y,Z$. Its $(1,0,0)$ component has no $X^4$ term and has opposite nonzero $XY^3,XZ^3$ coefficients. The second kernel is even under this exchange.

There is also a primitive class which extends for all $N\ge3$,
$$
 i\operatorname{Tr}\!\left(X[Y,B]L_+\right).
$$
Its classical variation is zero by $[Y,Y^2]=0$. Its triangle is zero by the two opposite placements of the matched pair. The [rank test](MULTIPLETS.md) finds a unit increment beyond all proper products and translations in each dimension. Thus primitivity alone would give a false positive for fortuity.

## A two-loop cancellation in a surviving state

Use the two products of [the level-14 relation](RELATION.md#the-two-products-in-three-colours), writing their combination explicitly to avoid confusing the product labels with fermions.
$$
 P=3S(\partial_+G_- -\partial_-G_+)
           -(\partial_+S)G_-+(\partial_-S)G_+,\qquad
 T=\partial_+(SG_-)-\partial_-(SG_+).
$$
In the source $(7,0;0,0)_5$ take $O_0$ to be the column `XXAXA`. Including the two fermion phases this means $O_0=-\operatorname{Tr}(X^2 A X A)$. It closes in universal words. In a word below $+$ or $-$ differentiates the preceding letter by the indicated divided derivative. A bare $L$ before a sign stands for the ghost, so `L+` gives $L_+$. The column $O_1$ is

| Coefficient | Word | Coefficient | Word |
|---:|---|---:|---|
| $-2$ | `XX- AL+` | $2$ | `XX+ AL-` |
| $N$ | `AAL-L+` | $-N$ | `AAL+L-` |
| $4/3$ | `XA- XL+` | $-4/3$ | `XA+ XL-` |
| $-2/3$ | `XL- X+A` | $2/3$ | `XL+ X-A` |
| $1$ | `XX A-L+` | $-1$ | `XX A+L-` |

The first correction of the operator is $\hbar(c_1/c_0)O_1$. In rational columns the tree on $O_1$ cancels the triangle on $O_0$. The triangle on $O_1$ gives $4NP/3$ modulo the tree image. Every active triple of $O_0$ has at most five scalar slots, so $Q_2 O_0=0$. Thus at every $N\ge4$,
$$
 d_2[O_0]=\frac{c_1^2}{c_0}\frac{4N}{3}[P]\ne0 .
$$
Here $d_2$ denotes the second induced coefficient after quotienting by all first images. The target $T$ is already lost at order one for $N=4$. At $N\ge5$ it survives. At $N=3$ the target $P$ is already lost at order one and there is no second differential into the singlets. [Block ranks](COLOURS.md#the-sum-of-cubes) establish all these exclusions.

At **four colours**, let $F_0$ be the 20-term mixed column in `five()` of [singlets.py](singlets.py), returned second. Every term contains exactly one each of $X,Y,Z,B,C$. This fixes a natural representative with no one-flavour term. Its closure uses four-colour identities. The fixed-leading-column tests give
$$
 \begin{aligned}
 d_1[F_0]=d_1[O_0]&=0,\\
 d_2[F_0]=d_2[O_0]&=\frac{c_1^2}{c_0}\frac{16}{3}[P]\ne0,\\
 d_2[F_0-O_0]&=0 .
 \end{aligned}
$$
This equality includes the freedom to change every first correction. There is no higher row. The difference survives and has a nonzero fortuitous coset. Its undotted term increases the rank even after all universal **classical** cycles, identities and boundaries are included. It is one of [five primitive directions](MULTIPLETS.md) in this character. The [direct action](FAN.md) is nonzero in the preceding space of the very same complex.

If a physical positive inner product realizes this second obstruction, its contribution to the squared norm on $\alpha [F_0]+\beta[O_0]$ is exactly
$$
 \frac{256}{9}\left|\frac{c_1^2}{c_0}\right|^2
 |\alpha+\beta|^2\,\|[P]\|_{E_2}^2 .
$$
The norm on the right is the quotient norm on the second page. The two initial states need not be orthogonal. The equality is for this outgoing matrix element and gives no absolute radial energy without matching the current. The cancellation illustrates why an operator which appears to lift can have a protected representative after adding a state which extends to higher colour.

## What remains at three colours

The classical identity for $X^3$ with traceless $X$ gives
$$
 \operatorname{Tr}(X^3 AA)=\tfrac12\operatorname{Tr}(X^2)\operatorname{Tr}(XAA).
$$
The identity term drops out because $\operatorname{Tr}(AA)=0$. In rational split columns the variation of `XAAA` is
$$
 \operatorname{Tr}(X^2 A X A)+2\operatorname{Tr}(X^3AA)
 -\tfrac1N\operatorname{Tr}(X^2)\operatorname{Tr}(XAA).
$$
Consequently the leading class `XXAXA` at $N=3$ equals $-2/3$ times `XX XAA` with the same phase on both columns. The factor `XAA` has rational first correction $N\operatorname{Tr}((\partial_+ A)L_--(\partial_- A)L_+)$ and no higher term. Thus this leading row has an extendible quantum completion by an actual marked product. A hit of the universal ancestor at page two is insufficient to infer a new finite class. One must exclude every other ancestor of the same finite operator.
