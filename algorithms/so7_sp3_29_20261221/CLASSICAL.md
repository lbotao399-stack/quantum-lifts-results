# Classical dimensions and proper products through 29

[Counts](README.md) · [Orthogonal checks](so/bounds.py) · [Symplectic checks](sp/bounds.py) · [Shared opening calculation](twice.cpp)

Use the relative divided-jet differential $Q_0\Psi=[\Psi,\Psi]/2$ on the generating field $\Psi$. Let $C$ be the universal trace complex, $I$ the evaluation ideal, and $Y$ the number of letters. At dotted counts $n_\pm$ and flavour counts $\theta_i$ the degree and level are
$$
d=n_++n_-+\theta_1+\theta_2+\theta_3,\qquad j=2d+n_++n_- .
$$
The admitted transposed Taylor types $t$ have $t_4\le2$, with absent rows read as zero, and $2d+|t_{>3}|\le29$. Here $|t_{>3}|$ counts boxes after row three. In the tables $A=1,B=2,\ldots$ give successive row lengths. For each of the 358 shapes the [native expansion](native.py) checks the two dotted strips, the power-sum counts and the graded product recurrence independently. The common reflection column is $+1$.

| Quantity including the unit where applicable | [SO(7)](data/so7-levels.csv) | [Sp(3)](data/sp3-levels.csv) |
|---|---:|---:|
| Charges | 6,383 | 6,383 |
| Length blocks | 72,265 | 72,265 |
| Nonzero cohomology blocks | 18,154 | 18,708 |
| Finite cochains | 2,284,629,648 | 2,275,093,256 |
| Classical cohomology | 12,423,506 | 12,412,940 |
| Stable image | 12,417,557 | 12,409,644 |
| Proper products | 12,411,110 | 12,400,233 |
| Modulo stable and proper | 2,610 | 2,921 |
| After removing also dotted translations | 982 | 2,415 |
| After removing instead all Taylor translations | 535 | 882 |

## What has to be bounded

At each $t$ the exact sequence for $I\to C\to C/I$ gives
$$
\begin{aligned}
\dim\operatorname{im}(H^Y(C)\to H^Y(C/I))
 &=\dim H^Y(C)-\dim H^Y(I)+\dim\ker(H^Y(I)\to H^Y(C)),\\
\dim H^Y(C/I)
 &=\dim\operatorname{im}(H^Y(C)\to H^Y(C/I))
   +\dim\ker(H^{Y+1}(I)\to H^{Y+1}(C)).
\end{aligned}
$$
We use the dual resolution, taking adjacent joins first. Open excess $p$ counts the odd ends, and $q$ is the excess of Taylor slots over letters on the positive closed hooks. Each odd opening raises resolution degree. For all rank assertions use [unit cancellation with the full differential](../so9_window_20261221/RANKS.md#saturation) over the rationals localized at 251. A pivot on a graded piece cancels by a Schur complement. A full minor of actual cycles in the remaining module excludes its outgoing differential. A rational dimension attaining its bound excludes both adjacent differentials. Induct in total degree to lift earlier surviving coordinates, retaining the section corrections before the next projection. The second section at 239 repeats the checks. The bounds below are on rational dimensions, including where a residue-field rank alone would only give an inequality.

## Two substitutions at closed excess one

In either one-part calculation, apply the [odd slot substitution](../so11_window_20261220/OPERATIONS.md#one-exterior-pair) twice to scalar restrictions. The first changes one slot to an alternating pair. Retain the open term and **every** corrected closed hook. In the second operation, to keep a single positive hook of excess one, either substitute on the all-open term, or act on the open part of a term already containing a hook. Acting inside that positive hook produces closed excess two or an open correction. In the latter case no positive hook remains.

[twice.cpp](twice.cpp) moves the chosen slot across all three or five slots of the spectator hook, branches it off and moves the new pair back. On each one-hook coefficient apply the ordinary cut $\delta$, followed by the scalar forward endpoint shift $U$. Vanishing of $U\delta$ is precisely vanishing of the cut modulo the forward image by the [endpoint contraction](../so11_window_20261220/RESOLUTION.md). The single excess-two hook cuts straight to zero closed excess. Thus the stack factors through the two positive $BA$ hooks. For $Y=12$, subtract from the full $q=2$ count the single $BAA$ times a length-ten top and the single $DAA$ times a length-eight top. At $Y=10$ the two-hook term cannot occur.

| Type | $Y$ | Trials | Total $q=2$ | Single hook | Stack rank | Rank at $q=1$ on its kernel |
|---|---:|---:|---:|---:|---:|---:|
| FDD | 12 | 182 | 2 | 1 | 1 | 17 |
| EED | 12 | 98 | 6 | 3 | 3 | 10 |
| EDDA | 12 | 239 | 9 | 4 | 5 | 18 |
| CBBBBA | 10 | 25 | | | 0 | 2 |
| CCBBB | 10 | 23 | | | 0 | 2 |
| DBBBB | 10 | 35 | | | 0 | 2 |

Both groups use the first three tests. The symplectic calculation also uses the last three. Since the stack reaches its upper bound, the kernel lifts and has no two-hook term. A single excess-two hook is supplied separately by adjoining that hook to a scalar dual restriction, with no term at excess one. Project the remaining one-hook coefficients by the full ordinary section. For the rank on the kernel of this projection one can use any independent pure-open tests. In particular [the checks](limits.py) take the **maximum** of the two one-hook ranks, never their sum. All other even coordinates of closed excess at least two are restrictions by marking none of the prescribed positive hooks. Their complements have length eight or are scalar at length ten. Marking a positive hook strictly decreases the closed excess.

## Seven orthogonal colours

Use [eight marked edges](../so7_window_20261221/README.md#identity-calculation). The dominance bound is now $Y-8\le6<8$. At every cycle type through fourteen the signed matching loss agrees with the Weyl computation at twice the Weyl vector $(5,3,1)$. The independent spin count gives 593,250 joined coordinates. The pure open and scalar calculation leaves 1,757 before adjoining positive hooks. After cancelling the first drops from excess one to zero, the upper bounds by identity length are

| $Y$ | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Multiplicity | 63 | 13 | 1,227 | 33 | 2,567 | 0 | 333 |

* At nine the rational top $CCC$ and its vertical strips give $1+2+3+4+3=13$.
* At eleven the [one-leg equations](../so9_window_20261221/RANKS.md#saturation) give three degree-twelve classes. The [mixed operation](../so9_window_20261221/RESTRICTION.md#the-mixed-action) on the preceding degrees gives 19 and 9 independent classes at $q=1,2$ together in degrees thirteen and fourteen. The remaining $q=3$ copy at $EDDA$ is generated from $q=2$ by dual Taylor lowering. On $BAAA$ contraction with reinsertion has factor $3(2+3)=15$, with terms acting on other factors of smaller closed excess.
* The missing zero-hook class is $ECCAA$ at $Y=11$. [two.py](so/two.py) builds the simultaneous reverse-shift kernels packet by packet. Equal odd $B,D$ paths require the negative exchange sign. The four section dimensions are $270,440,18,159$ out of $385,699,25,249$. Write $\alpha$ for the scalar reverse shift. Project the ordinary cut by $1-U\alpha/22$. The resulting $1691\times887$ matrix has rank 541. Clear denominators by row, choose 541 independent columns and rows at 251, solve for all 346 remaining columns on that minor **over the rationals**, and multiply back on every row. The preceding dimensions $85,430$ and zero cohomology give incoming rank $430-85=345$. Thus $887-345-541=1$. The length-twelve source above it is exhausted by two stable restrictions, so there is no further incoming drop.
* All 465 even scalar coordinates are restrictions. At nonzero open excess use the one-pair operation with its compensating section and the preceding two-substitution test. At length twelve only $GBBB,FCBB,ECBBA$ have a shortfall. The rational one-leg kernels after gauge elimination and subtraction of redundant hooks have dimensions $14-6+6=14$, $22-13+11=20$, $16-13+8=11$. The restrictions reach $13,19,10$. These are also upper bounds since the stable dimensions are $13,19,10$ and the diagonal ranks zero. When using these degrees as parents [the replay](so/replay.py) omits all three open spaces entirely and still attains the next bounds. No unproved lift is used.

The first three bullets give $3+19+9+1+1=33$. The [per-type records](data/so7.json.gz) store the open dimensions, outgoing ranks, first drops, deletions and rational systems.

## Symplectic rank three

Use the [two-part resolution](../sp3_window_20261221/RESOLUTION.md) with $F_4^p$ and $G^p$ of original lengths $d-p-q$ and $d-2-p-q$. The extension to $Y=14$ changes the following bounds.

1. For the line quotient of degree $2n$ at $n\ge4$ the even-row partition has size $2(Y-n)$. The only new case with second row above eight at $n=4$ is $(10,10)$. The shifted entries of $(8,10,10)$ are singular. Otherwise at most one exchange is required. The odd first-row output list is unchanged in form.
2. For the two-dimensional quotient the auxiliary degree satisfies $p+q\le5$, so the Laplacian bound $q(9-p)>0$ still holds at positive auxiliary degree $q$. Here $q$ temporarily refers to the symmetric power of auxiliary slots. A kernel row of size ten after the edge contraction requires zero auxiliary degree. The shifted weight from $(9,9,10)$ is singular. In the terms before contraction the kernel row from the exterior slots is at most $p$.
3. The [bordered determinant check](sp/level.patch) tests 61 dominant weights. On each, the ordinary differential rank bound is the alternating sum of multiplicities from $F_4^2$ onwards. The only subtraction is $7-1$ at $(13,9,4,2)$. Bounds $0,1,2,3,4,5,6$ occur $29,14,9,6,1,1,1$ times. In both fields the bordered matrix reaches one more, proving the connecting isomorphism on each unwanted weight.

The Weyl calculation from $(3,2,1)$ agrees on every cycle type with the even-row loss. There are 1,068,972 relation cochains and 24,380 coordinates after joining. The anticommutator vanishes in 380,325 entries on 107 common diagrams. Before adding positive hooks the two cohomologies have dimensions 2,038 and 365 with crossing rank 337. After the [two additional drops](TRANSFER.md) the totals are

| $Y$ | $q=0$ | $q=1$ | $q=2$ | $q=3$ |
|---|---:|---:|---:|---:|
| 8 | 76 | 0 | 0 | 0 |
| 10 | 432 | 489 | 293 | 61 |
| 11 | 1 | 0 | 0 | 0 |
| 12 | 885 | 1,306 | 378 | 0 |
| 14 | 333 | 0 | 0 | 0 |

The only odd coordinate is $G^0$ at $ECCAA$. At that type the two length-twelve classes at $q=1$ lift from scalar restrictions by the one-pair operation. Hence no incoming map reaches the odd coordinate. In the pure $G$ subcomplex there is no remaining length-ten destination at this type. Cancelling a cross pair uses a one-pair source to remove a two-pair target and leaves the remaining two-pair sources with only two-pair values. This excludes the outgoing differential. All other types have even support.

The [restriction checks](sp/bounds.py) use the distinct-plane Pfaffian calculation on scalar tops, then the ordinary and two-substitution tests. For the two-pair part the [previous bottom minors](../sp3_window_20261221/RANKS.md#rank-in-the-stable-complex) at $FCC,FDAA$ and their admitted vertical strips supply all 16 length-ten coordinates. The [transferred columns](TRANSFER.md) supply all nine at length twelve. At length ten the kernels of the primal identity map from $EBBB,CBBBB$ and their vertical strips have dimensions $8+4=12$ in Taylor multiplicities. They attain all restriction shortfalls. At length twelve the four shortfalls at $GBBB,FCBB,FBBBA,ECBBA$ are forced by the diagonal bound. Their ideal dimensions $14,20,14,11$ exceed the respective stable dimensions $13,19,13,10$ by one.

## Products and translations

Subtract the unit and connected hooks of lengths two, four and six from the stable image. Newton identities and translation reduce every higher connected row. For the orthogonal length-ten quotient the multiplication domain is the length-eight quotient times a quadratic hook. On the dual, deleting the positive hook reads the leading closed excess. At zero closed excess the only remaining candidate is $ECCAA$. In the full domain the Pieri multiplicities force one relation each at $CCCB,DCCA,ECC$, then one new relation each at $CCCBA,DDCA,EDC$ after subtracting their earlier vertical strips. The kernel is closed under translations and lowerings. At $ECCAA$ two forced relations among five inputs leave rank at most three. Positive-hook deletion gives rank $2+1=3$. Thus exactly one primitive remains among four. There are no smaller odd factors for the three orthogonal length-eleven classes.

On the symplectic side [quadratic deletion](TRANSFER.md#products) generates all four length-eleven classes. No odd proper product has length nine. There is no positive factorization of the extra $ECCAA_{10}$ class modulo stable products. The common native ledger uses [the intersection of the two dotted translations](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections). Quotienting by all Taylor translations instead leaves $CCC_8,ECCAA_{10},GBBB_{11},FCBB_{11},ECBBA_{11}$ on the orthogonal side and $EBBB_9,CBBBB_9,ECCAA_{10}$ on the symplectic side.
