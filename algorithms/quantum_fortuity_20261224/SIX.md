# Twelve quantum fortuitous generators at six colours

[Definition](README.md) · [Four-colour example](BIRTH.md) · [Third differential](THIRD.md) · [Eight colours](EIGHT.md) · [Which spectators work?](SUPPORT.md#the-spectator-experiment) · [Product exclusion](lower22.py) · [Rank test](birth22.py)

In the $\mathcal N=1$ sum-of-cubes theory take **any ordered pair** of distinct scalar flavours $X,Y$ with trace-dual fermions $A,B$. Write
$$
 O_X=-\operatorname{Tr}(X^2 A X A),\qquad
 O_Y=-\operatorname{Tr}(Y^2 B Y B),\qquad
 t_X=\operatorname{Tr}X^2,\quad t_Y=\operatorname{Tr}Y^2.
$$
At $SU(6)$ and $(E,J_L,J_R)=(10,1,0)$ the following undotted leading terms admit quantum completions,
$$
 \begin{aligned}
 &O_Y\,t_Xt_Y,\\
 &2O_X\,t_Y\operatorname{Tr}(XY)
     +3O_Y\big(\operatorname{Tr}(XYXY)-(\operatorname{Tr}(XY))^2\big).
 \end{aligned}
$$
They give **twelve independent classes** for the six ordered pairs. Every nonzero combination extends in colour through first order but loses all ancestors at second order. It stays nonzero after quotienting by the full extending image, all proper products of surviving classes and spacetime translations. This is primitivity in the ordered complex. It does not assert that each is a superconformal primary.

The first example distinguishes two ways of dressing the same lifting operator at the same energy. At six colours the [one-trace tests](COLOUR18.md) show that $O_Y$, $t_YO_Y$ and $t_XO_Y$ all have nonzero second differential. Yet
$$
 \begin{array}{c|c|c}
 \text{Leading term} & \text{Survives at six colours} & \text{Admits an extending completion}\\ \hline
 t_Y^2 O_Y & \text{yes} & \text{yes}\\
 t_X t_Y O_Y & \text{yes} & \text{no}
 \end{array}
$$
Indeed $[t_Y^2 O_Y]=-\tfrac16[t_Y^3 U_Y]$ with $U_Y=-\operatorname{Tr}(YBB)$ by the [power identity](POWER.md). The first term has a different product ancestor even though its original universal expression has a [third differential](THIRD.md). In the second term the replacement is impossible. The factorization visible at zero coupling is lost. This test uses the same scalar interaction and the same finite gauge group throughout.

## What a scalar background can detect

The two rows above have different discrete flavour characters. To match even the character of the second row, compare it with $t_X^2 O_X$ instead. Both have phase $(2,0,0)$ and negative charge conjugation. The sum over the two choices of spectator $Y,Z$ is even under their exchange, as is $t_X^2 O_X$.

Subtracting a product with a universal completion leaves
$$
 t_Xt_Y R_Y,\qquad
 R_Y=O_Y+\tfrac16 t_Y U_Y
   =-\operatorname{Tr}\!\left[\left(Y^2-\tfrac16 t_Y 1\right)B Y B\right].
$$
On **every ordinary solution of the scalar F-term equations** this polynomial vanishes, even with the fermions kept formal. In tree cohomology it satisfies
$$
 [t_Xt_Y R_Y]\ne0,\qquad [t_Xt_Y^2R_Y]=0 .
$$
The first follows from exclusion of all alternate ancestors below, the second from the [power identity](POWER.md). In fact [every matrix entry of $Y$ kills the first class](SUPPORT.md), and the class has a nonzero germ on a locus with continuous unbroken gauge symmetry. Likewise one can replace both $O_X,O_Y$ in the other generator by $R_X,R_Y$ without changing its coset. This second reduced expression has [a nonzero germ on a fully broken vacuum](LOCUS.md#two-quantum-tests-on-the-same-background). The first has [a nonzero germ throughout the $Y=0$ locus](VACUA.md). These statements describe the leading terms. They do not identify ordinary multiplication with the interacting product. In [orthogonal SQCD](SQCD.md) the odd class can instead be detected directly at a Higgs background by the residual gaugino.

## The four pairings

Use the [level-22 grading and characters](THIRD.md#computing-the-third-coefficient). All four entries below have phase $(2,0,0)$, meaning the phase of $X^2$, and negative charge conjugation. Use both signs for exchange of the remaining two flavours $Y,Z$, with the same exchange of their duals. The sources are given **before** the exchange projection. Write $P_X=P$ for the [level-14 partner](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) and $P_Y$ for its flavour exchange.

| Source | Universal second image in units of $(4N/3)c_1^2/c_0$ |
|---|---|
| $O_X\operatorname{Tr}(XY)t_Y$ | $P_X\operatorname{Tr}(XY)t_Y$ |
| $O_Y t_Xt_Y$ | $P_Y t_Xt_Y$ |
| $O_Y(\operatorname{Tr}(XY))^2$ | $P_Y(\operatorname{Tr}(XY))^2$ |
| $O_Y\operatorname{Tr}(XYXY)$ | $P_Y\operatorname{Tr}(XYXY)$ |

The [universal calculation](THIRD.md#exact-ranks-for-variable-colour) proves that these four sources have zero first differential and independent second images in each exchange sign. This exhausts the second differential from the undotted row in the two signs. In the actual colour spaces the ranks are

| Action in either sign | $N=6$ | $N=7$ | $N\ge8$ |
|---|---:|---:|---:|
| Second rank on the four sources | 2 | 4 | 4 |

At six colours the relations on the four targets, modulo **all** first images, are exactly
$$
 (0,1,0,0),\qquad (2,0,-3,3).
$$
Each of the other three targets individually has nonzero second-page class. Thus the second displayed generator requires the specified linear combination. Both signs have the same coefficients. Adding and subtracting the projections recovers the individual ordered pairs. Cycling the distinguished phase gives the independent $(0,2,0)$ and $(0,0,2)$ sectors.

The coefficients here multiply ordinary defining traces. The last source has two traces. The first three have three. In the [weighted bases](THIRD.md#computing-the-third-coefficient) the second relation at six would read $(2,0,-3,2)$. The verifier changes coordinates on the actual words and tests $(2,0,-3,3)$.

## Survival and alternatives

With the rational split $D_0$ and triangle $D_1$ write $D$ for their matrix through the second correction,
$$
 D=\begin{pmatrix}D_0&0&0\\D_1&D_0&0\\0&D_1&D_0\end{pmatrix}.
$$
Use all spin-compatible correction columns. The [flip projection](CENSUS.md#trace-identities-and-spin) may include spin two, which cannot alter a test on a singlet. Reduce every output by the last two block columns. In the resulting quotient denote the image of the first block column by $L$. For the four sources $u$ the columns $Lu$ are independent before identities. Finite closure requires $Lu$ to lie in the projection of the **output** identities. An extending leading term requires $Lu$ to lie in $L$ applied to the **input** identities. Any change by a finite incoming tree boundary can be absorbed by a universal boundary, since its primitive has a word lift. No incoming positive shift contributes to the undotted row.

| Quantity at six colours | Exchange $+$ | Exchange $-$ |
|---|---:|---:|
| Rank of the two correction columns together | 10,641 | 10,079 |
| Input identities at length nine | 287 | 267 |
| First correction output identities at length nine | 349 | 336 |
| Second correction output identities at length eight | 14 | 10 |
| Rank of all correction output identities after reduction | 192 | 195 |
| Increment from adjoining the four sources to that span | 2 | 2 |
| Rank of $L$ applied to input identities | 221 | 209 |
| Increment from adjoining the four sources to this last span | 4 | 4 |

Adjoining **only** the last output identities still leaves rank four on the sources. Their partners are taken by first images that need a six-colour identity in the earlier equation. The two surviving combinations in each sign are independent of every possible alternative ancestor. In particular the disappearance of the second image tests survival, while the last two lines test fortuity.

The final correction cannot remove these four directions. For negative exchange the last output is empty. For positive exchange its [three tree classes](THIRD.md#the-two-independent-derivative-combinations) are already images through the second map. A direct solve of all three correction rows gives rank 10,994 with the six-colour identities adjoined. Adjoining the four sources again gives increment two with exactly the two relations above. No later row fits the charges. This proves actual survival in the ordered complex.

## Excluding products of lower survivors

The [lower calculation](lower22.py) uses undotted projections. A translation contributes nothing there. A positive correction to a marked product carries both dots, so only ordinary leading products can occur. Binary splits of the length nine suffice by grouping the factors. A lower input of length at most five has no identity in any equation through its last possible shift. A pure scalar input of any length also closes universally. When both leading factors have solutions before identities, their marked product has such a solution. At the target charge [constant rank](THIRD.md#exact-ranks-for-variable-colour) then gives a regular family. For the exclusion it would suffice to work at the specialized colour parameter alone.

There remain lengths $2+7$ and $3+6$. The short partners with possible nontrivial complements have $(\Theta,Y)=(2,2),(3,2),(3,3),(4,3)$, where $Y$ now counts letters. The $(3,2)$ space is zero. The other cases give six scalar bilinears, two cyclic scalar cubics and three independent length-three classes with one dual. Matching the total phase and the charge-conjugation sign gives eleven possibilities. Up to flavour permutations the seven checks on the longer factor are

| $(\Theta,Y)$ | Phase | Charge conjugation | Universal leading image at six | Additional finite |
|---|---|---|---:|---:|
| $(9,7)$ | $012$ | $-$ | 13 | 0 |
| $(9,7)$ | $222$ | $-$ | 9 | 0 |
| $(9,7)$ | $000$ | $-$ | 12 | 1 |
| $(8,6)$ | $122$ | $+$ | 0 | 0 |
| $(8,6)$ | $122$ | $-$ | 0 | 0 |
| $(7,6)$ | $022$ | $+$ | 2 | 0 |
| $(7,6)$ | $001$ | $+$ | 2 | 0 |

The one additional neutral lower class already needs a finite identity at tree level. Its product with $t_X$ is included explicitly. Adjoining this product to $L$ of the input identities still leaves increment four for the four test columns in either exchange sign. Thus all twelve new directions survive the product quotient. The argument allows cancellation of leading products and division by the loop parameter, since a positive shift can never create a new undotted coefficient.

[Verification](birth22.py) uses exact rational elimination. A reverse pass through the pivots computes the reduced image of each output coordinate once. The many dense finite identities can then be tested by linear combination. [Trace enumeration](words22.py) and the independent permutation count agree on the dimensions before and after imposing identities.
