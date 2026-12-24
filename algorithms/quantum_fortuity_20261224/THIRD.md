# Two scalar traces postpone the pairing by one order

[Quantum fortuity](README.md) · [Twelve six-colour generators](SIX.md) · [Eight-colour cancellation](EIGHT.md) · [One scalar trace](COLOUR18.md) · [The replacement at all colours](POWER.md) · [Calculation](third22.py)

Use the same $\mathcal N=1$ interaction $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$. For the trace dual $A$ paired with $X$ set
$$
 t=\operatorname{Tr}X^2,\qquad O_0=-\operatorname{Tr}(X^2AXA).
$$
At **every $N\ge8$**, the first nonzero differential on $O_0$ and on $tO_0$ is $d_2$. On $t^2 O_0$ it is **$d_3$**. With the [tree and triangle factors](RELATION.md#how-to-check-the-matrices) $c_0,c_1$,
$$
 \begin{aligned}
 d_2[O_0]&=\frac{4N}{3}\frac{c_1^2}{c_0}[P],&
 d_2[tO_0]&=\frac{4N}{3}\frac{c_1^2}{c_0}[tP],\\
 d_1[t^2 O_0]&=d_2[t^2 O_0]=0,&
 d_3[t^2 O_0]&=-\frac32 N^3\frac{c_1^3}{c_0^2}[P_{22}]\ne0 .
 \end{aligned}
$$
The first two statements use [level 14](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) and [level 18](COLOUR18.md). The last is the entire third differential in the phase and charge-conjugation sector below, before imposing finite identities. Its direct $Q_3$ and $Q_2$ terms vanish. The first correction to the supercharge acts three times, with two intervening solutions of the lower equations.

After multiplication by $\operatorname{Tr}(YZ)$ the third partner persists at eight colours. The [level-26 calculation](EIGHT.md) finds a different source for this partner in the finite theory. Their combination survives.

## The two independent derivative combinations

As in the [level-18 table](MATCHING.md#every-second-pair-at-the-specified-charges), write $\partial_\pm=\partial_{+\dot\pm}$, $L_\pm=\partial_\pm c$ for ghost jets, and
$$
 S=\operatorname{Tr}(L_- L_+),\quad
 S(X)=\operatorname{Tr}\big(X(L_- L_+-L_+ L_-)\big),\quad
 G_\pm=\operatorname{Tr}(XL_\pm).
$$
The physical gaugino is represented by $-L_\pm/2$. The products below have two scalar slots in total, so no positive contact correction contributes. The three terms in the curl of $S S(X)G_\pm$ are
$$
 \begin{aligned}
 D_S&=S(X)\big((\partial_+S)G_--(\partial_-S)G_+\big),\\
 D_{S(X)}&=S\big((\partial_+S(X))G_--(\partial_-S(X))G_+\big),\\
 D_G&=S S(X)\big(\partial_+G_--\partial_-G_+\big).
 \end{aligned}
$$
They are a basis of the last tree cohomology in this sector. The first partner $P$ in the opening equations is $3S(\partial_+G_--\partial_-G_+)-(\partial_+S)G_-+(\partial_-S)G_+$. The rows of the following table are independent before identities.

| Combination | $D_S$ | $D_{S(X)}$ | $D_G$ | Fate before identities |
|---|---:|---:|---:|---|
| $P S(X)$ | $-1$ | $0$ | $3$ | Hit at order two from $O_0 S(X)$ |
| $P_{22}$ | $12$ | $-11$ | $8$ | Hit at order three from $t^2 O_0$ |
| Curl of the entire product | $1$ | $1$ | $1$ | Survives |

The third partner is defined modulo the second. In particular $[P_{22}]=11[4D_G-D_{S(X)}]$ on page three. One can test the result kinematically. On divided jets of slot count $\Theta$ with $g,h$ plus and minus dots, the [free plus lowering](RELATION.md#the-two-products-in-three-colours) removes one plus with coefficient $\Theta+g+h-1$ when $g>0$. Its values on the three columns are $(3,4,1)S S(X)G_-$. Thus
$$
 -3+3=0,\qquad 12\cdot3-11\cdot4+8=0,\qquad 3+4+1=8.
$$
Both partners have zero lowering. The total derivative does not. The matrix calculation below makes no assumption that this free lowering acts on interacting cohomology.

## Who took the original partner?

The product $t^2P$ is nonzero at tree level. It is already a first image **in universal trace words**. Here is an explicit earlier source. In the [rational trace convention](CUBIC.md#the-operator), a space separates traces, the minus suffix indicates one minus derivative and every matter dual carries its factor $i$. For $K_-$ take the following coefficients, each applying to every word on its row. Exchange the two dotted signs for $K_+$.

| Coefficient | Words |
|---:|---|
| $1/(2N)$ | `XX XX XA-` |
| $2/N$ | `XX XX X-A` |
| $-3/2$ | `XX XXXA-`, `XX XAL-A` |
| $-3/N$ | `XX XX- XA` |
| $3$ | `XX XX-XA` |
| $-57/8$ | `XX XAAL-`, `XX XL-AA` |
| $81N/8$ | `XXXAAL-`, `XXXL-AA`, `XXAAXL-`, `XXL-XAA` |
| $-81N/8$ | `XXXAL-A`, `XAXAXL-` |

The check `earlier_target` gives
$$
 Q_0 K_\pm=0,\qquad
 d_1[K_- G_+-K_+G_-]=-c_1[t^2P].
$$
The powers of $N$ in $K_\pm$ are $2-k$ for $k$ traces. Thus in the weighted bases below the source and target each have constant coordinates up to a common scalar. Testing the affine equation at four and eight suffices. A marked product with a surviving scalar gives $d_2[t^2O_0]=(4N/3)(c_1^2/c_0)[t^2P]$, which is zero on its page. Solving one order further determines whether the resulting class survives.

## Computing the third coefficient

Use $j=2(E+J_L)=22$ with energy and spins $(E,J_L,J_R)=(10,1,0)$. Take negative charge conjugation and phase $(2,0,0)$ under the three cube-root changes, with inverses on the duals. First take positive $Y,Z$ exchange, simultaneously exchanging $B,C$. For $p$ derivatives of each dotted sign the scalar slot count is $\Theta=11-3p$, and the input and output lengths are $9-p,10-p$.

The [enumeration](words22.py) uses all trace orders and partitions, including gauge antifields and the other two flavours. The spin calculation keeps flip parity $(-1)^p$ at zero magnetic weight, hence only even spins. It retains the singlets and does not mix them with the higher spins. At $p=3$ the singlet projector on this quotient is $1-J_-J_+/6$ for the dotted spin generators. The last output has 86 singlets, outgoing tree rank 11 and incoming tree rank 72. The remaining $86-11-72=3$ are the three product directions above. With negative $Y,Z$ exchange the last row is empty.

The independent [permutation character calculation](INDEX.md#counting-the-colour-invariants) counts each cochain space. For a permutation cycle of length $k$ use the sign $(-1)^{k-1}$ on an odd letter for ordinary dimensions. When including an exchange, an odd cycle must use a fixed letter. An even cycle uses each of a pair equally. This applies independently to the dotted flip and the flavour exchange. Finite identities use the signed sum on $N+1$ defining lines with the signs for odd slots. Each generated space must attain the independent character deficit.

No three active letters can supply the six slots for $Q_2$. There are at most two slots above one per letter at $p=0$. At $p=1$ the eight letters use eight slots and at most two letters are ghosts. At $p\ge2$ there are at most five slots. The same count excludes nine on four letters, and no fourth shift fits. Thus for the rational tree and triangle $D_0,D_1$ the equations through the last row are
$$
 D_0u=0,\quad D_1u+D_0u_1=0,\quad
 D_1u_1+D_0u_2=0,\quad D_1u_2+D_0u_3=-\tfrac32N^3 P_{22},
 \qquad u=t^2 O_0 .
$$
The $i$th correction carries $\hbar^i(c_1/c_0)^i$. The [program](third22.py) solves these equations as polynomial identities, in the symmetry projection. Averaging any solution and projecting to spin zero give actual representatives.

To reproduce the coefficients, weight a $k$-trace basis vector on row $p$ by $(4/N)^k(N/4)^p$. The [tree is constant](COLOURS.md#why-the-ranks-stabilize) and the triangle affine in
$$
 x=\frac{N^{-2}-4^{-2}}{8^{-2}-4^{-2}}.
$$
In the weighted bases the displayed target has coefficient $-96$. Write $D+xB$ for the matrix from correction rows one through three at $x=0$ plus its variation. Starting from the residual $D_1(x)u+96P_{22}$, cancel the constant term with $D$ and pass $B$ applied to that correction to the next power of $x$. The term of degree four is then zero. The same test starting from $t^2P+18P_{22}$ ends with zero at degree three. The latter equation uses $t^2P$ in row two and $P_{22}$ in row three. These two solves need only $X,A,c$ words. Exclusion of other solutions uses **all** words.

## Exact ranks for variable colour

In each sign the [four products](SIX.md#the-four-pairings) give the entire second image from row zero to row two. In positive exchange there is also the second image $P S(X)$ from row one. The following are outgoing ranks before the finite quotient. Higher spins retained by the flip projection are included in the cochain and tree ranks.

| Exchange | Input dimensions | Tree ranks | First ranks | Second ranks | Third rank |
|---|---|---|---|---|---:|
| Positive | $8980,15393,5381,403$ | $4756,8243,2385,158$ | $15,13,0$ | $4,1$ | 1 |
| Negative | $8718,14875,4499,0$ | $4678,8003,2063,0$ | $16,13,0$ | $4,0$ | 0 |

On two adjacent rows the variable part of the triangle alone adds zero to the sum of the two tree ranks. This proves that the induced first map is constant. After a fixed linear solve on the tree image, the second map into the quotient by the first images has degree at most two. At $x=0,1,-1$ the [second test](third22.py) checks the same independent target columns with the same coefficients on the displayed sources. The ranks on both three-row intervals are exhausted by those columns. Projecting off their fixed span gives zero at three values, hence identically. The four fixed sources at row zero give a constant right inverse on that image in weighted coordinates.

For the third upper bound, take any constant element of the first kernel at row zero. Subtract the four sources with polynomial coefficients of degree at most two to cancel its second image. These combinations span the second kernel at every value, since elements in that kernel have zero subtraction there. For each combination the first correction by a fixed tree solve has degree at most three. Its residual at the next row has degree at most four. Remove the first-image component by a tree cycle of degree at most four, using constancy of the first map. Now the second correction needs degree at most five. The third obstruction has degree at most six modulo the fixed earlier images. At $x=0,\pm1,\pm2,\pm3$ the full rank is 15,576, one more than the sum of all earlier ranks. At each point $P_{22}$ supplies this one image and the total derivative remains independent. Projecting off the $P_{22}$ line therefore gives zero identically. This proves the upper bound. The separate polynomial solution and independence of $P_{22}$ modulo $P S(X)$ give the lower bound everywhere.

The ranks are consequently constant, also for every truncation from row zero. A nonzero maximal minor at the dimension of interest gives a pivot solve regular there. Thus every universal solution used in this comparison extends in colour.

## Where the third pairing disappears

For a fixed leading source at eight colours the only identities that can change the correction test occur in the first correction output, which has nine letters. At seven colours there are 53 such identities and none in the next two outputs in positive exchange. At six colours there are 14 in the second correction output and none in the last output. The entries below count the three product classes on the last row. They are tree independent throughout this range.

| $N$ | After the first map | After the second map | After the third map |
|---|---:|---:|---:|
| 6 | 2 | 0 | 0 |
| 7 | 3 | 1 | 1 |
| 8 and above | 3 | 2 | 1 |

At six the total derivative is a first image. The [full two-step preimage test](birth22.py) kills the two remaining directions. At seven both $P S(X)$ and $P_{22}$ are second images and the total derivative survives these tests. The [last check](birth22.py) admits arbitrary finite undotted sources at seven and eight. In addition to the first correction identities, it includes all 83 and 16 respective identities in the ten-letter tree output. The combined identity columns add 68 and 19 to the universal matrix rank. The total derivative adds one further unit in each case. From nine colours on, even the ten-letter output has no identities in this projection.

For the leading comparison there is a sharper conclusion, independent of extra finite sources. At $N\ge8$ the image of the single universal third pair is still nonzero on page three. Thus a leading class surviving at finite colour with an ancestor through order two already has a closed ancestor. At $3\le N\le7$ the [power identity](POWER.md) supplies a closed product with the same finite leading term as $t^2O_0$, allowing the zero product if this term vanishes. Subtract the difference of those two ancestors with the coefficient needed to cancel any universal third obstruction. The finite leading class stays unchanged. In this entire sector **no undotted survivor first loses all ancestors at the third equation**. The third pairing really acts on states, while the [new fortuitous generators](SIX.md) are decided at order two.
