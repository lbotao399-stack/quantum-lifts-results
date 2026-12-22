# The symplectic trace ideal through seventeen slots

[Counts](README.md) · [Two-prime checks](receipt.txt) · [Degree sixteen](../../sp4_33_20261221/RANKS.md) · [Resolution](../../sp3_window_20261221/RESOLUTION.md)

Use the variables and maps of the linked endpoint resolution. For Taylor degree $d$ and number of letters $Y$, write $I$ for the finite trace ideal in the universal trace complex $C$. The subscript on a Taylor diagram counts letters. Its row lengths in transposed convention are $A=1,B=2,\ldots$.

## Endpoint calculation

The sign twist on endpoints selects even rows of first length at least ten. In the line-quotient calculation of the resolution take $n\ge5$ and an even-row partition $\lambda$ of $2(Y-n)$. A shifted exchange in $(2n,\lambda)$ needs $\lambda_1\ge2n+2$. Then
$$
\lambda_2\le2(Y-n)-2n-2\le12.
$$
For $\lambda_2\ge2n+2$ equality is forced throughout, giving $(10,12,12)$. After subtracting position starting at zero the first and third entries are both ten. This weight is singular. There is at most one exchange on nonsingular weights.

For the two-dimensional quotient and auxiliary degree $q$, the number of odd ends $p$ satisfies $p+q\le6$. The auxiliary Laplacian bound $q(11-p)$ is positive for $q>0$. The quotient weights are $(11+2q-2i,11+2i)$ for $0\le2i\le q$. The leftover even first row is at most $2(Y-11-q)\le12$. Its only failure of dominance gives $(11,11,12)$, again singular by equality of the last two shifted entries. Thus the two lists to cancel still agree. They have two odd rows of lengths at least eleven, then even rows.

Use $A$ for the opening of an ordinary edge by $yy^{\mathsf T}$, $B$ for substituting $y$ for the odd end and $\pi$ for invariant projection in the [endpoint formula](../../sp3_window_20261221/RESOLUTION.md#the-map-between-them). The connecting map from the one-pair presentation $F_5$ to the two-pair presentation $G$ is $T=\pi BA^5/5!$. The bound on the preceding rank is the multiplicity of the weight in $F_5^2$ minus that in $F_5^3$. The multiplicity in $F_5^4$ vanishes in each test. Appending the determinant pairing increases the rank by one at both primes.

| Preceding rank | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Weights | 44 | 20 | 20 | 11 | 3 | 3 | 4 | 2 | 1 |

Independently, at every cycle type through length seventeen the folded $C_4$ Weyl multiplicity equals the stable multiplicity minus the lost diagrams. Taking joins first on 10,231,107 identity cochains gives 105,873 coordinates, counting multiplicity spaces. Across 174 diagrams the cut and $T$ anticommute on 5,793,641 entries. Before adjoining positive hooks the two ordinary cut cohomologies and their ranks after crossing are
$$
7\,873-966=6\,907,\qquad1\,039-966=73 .
$$

## The three odd coordinates

From now on $q$ is the total excess of slots over letters on positive closed hooks. The original lengths are $d-p-q$ on $F_5^p$ and $d-2-p-q$ on $G^p$. [whole.py](whole.py) tensors the two remaining lists with positive hooks, with exterior powers for odd factors.

| $Y$ | $q=0$ | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|---:|
| 10 | 132 | 0 | 0 | 0 | 0 |
| 12 | 1,088 | 1,069 | 714 | 189 | 12 |
| 13 | 3 | 0 | 0 | 0 | 0 |
| 14 | 3,170 | 4,346 | 1,653 | 78 | 0 |
| 16 | 2,587 | 1,598 | 0 | 0 | 0 |

Cancel unit minors over the rationals localized at 251, first in each presentation and then between them. The table bounds cohomology. Its only odd entries are at $GCCAA,GDCAA,HCCAA$. The [degree-fifteen calculation](../../sp4_33_20261221/RANKS.md#the-odd-direction) proves the first copy in $H^{13}(I)$. It is of minimum degree there, hence killed by lowering. The [nonrow lowering composite](../../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) gives both independent admitted translations in degree sixteen. These exhaust the odd bounds, excluding all incident residual maps. The remaining differential changes parity and is zero. This also proves base change for the stored pairs. Localizing at 239 gives the same argument.

## Restricting universal duals

Compute the rank dual to $H^Y(I)\to H^Y(C)$. Start with the scalar restrictions by the [distinct-plane identities](../../sp4_window_20261221/RANKS.md#remaining-ranks). Apply the [exterior-pair substitution](../../sp3_window_20261221/RANKS.md#rank-in-the-stable-complex) on zero-hook projections. Take the hook coordinates first, subtract their exact parts by the cut section, and project the open components on the kernel. In the induction every one-hook deficit occurs at minimum level 34, as checked in `filtration`. A substitution increasing degree by one removes one box and adds two, so the minimum level increases by at least one. Hence every required earlier one-hook kernel has full row rank and lifts. Independent columns of the projected open image lift even when its upper bound has slack.

Two mixed calculations increase the combined bound. Use [input.hpp](input.hpp) on actual first substitutions of scalar restrictions. Set the long hook to zero and remove the unmarked quadratic circle in the quadratic-hook coefficients. At base length twelve, deleting a quadratic is the entire unmarked-circle test since a further circle would leave fewer than ten letters. Its rank is bounded by the sum of the ten-letter scalar multiplicities over horizontal two-strip removals. At base length ten there is no circle. The constraints attain these bounds and are imposed before the [mixed substitution](../../so9_window_20261221/RESTRICTION.md#the-mixed-action). This excludes a second positive circle. At $CCBBBB_{12}$ and $EEDB_{14}$ the ranks in closed excess two and one jointly, less the excess-two ranks, are
$$
3-1=2,\qquad26-1=25.
$$
The corresponding one-hook tests alone gave one and 24. These are combined minor bounds. They use no lift of a kernel inferred solely from a modular zero.

### Closed excess at least two

There are at most four letters in positive hooks since the open base needs ten. Two positive hooks must both be quadratic. For a scalar base multiply its universal dual by the desired two hooks before restriction. Marking either hook lowers closed excess. For a nonscalar base the only two-hook case has degree eleven and length ten, with two copies of $BA$ and three Taylor rows at most.

In three slots of flavour space the five-even-block relation has dimension $\binom{10}5=252$. Take the five blocks quadratic. In the distinct-assignment expansion merging two blocks gives a quartic and three quadratics, each merger with the same nonzero coefficient. Translate the relation once and project to the term translating the quartic. The hook projection on a symmetric four-tensor and an added vector is five times the identity less the sum over the five positions of the added slot. [quartic.py](quartic.py) retains every pair of blocks and each placement with multiplicity. Both fields give
$$
\operatorname{rank}(2352\times756)=678=3\cdot252-\binom{13}{2}.
$$
The kernel contains the symmetric eleven-slot tensors of dimension $\binom{13}{2}$. The [shape count](whole.py) gives 678 for the entire length-ten, degree-eleven identity space in three flavours. Thus duals with a $DA$ hook and three scalar quadratics alone span its restrictions. Multiply these duals by the two $BA$ hooks. Leaving $DA$ and even one $BA$ unmarked would leave at most $14-4-2=8$ letters for the identity. Therefore the part with two unmarked positive hooks is precisely the prescribed exterior square times the original restriction.

For a single hook of length $k$ raise its excess from $q-1$ to $q$ by the [sum of slot substitutions](../../so11_window_20261220/RANKS.md#saturation-by-actual-cycles). The contraction and reinsertion composite on $(k,1^q)$ is $q(k+q)$, a unit. Terms acting elsewhere have lower excess or the two-hook form just treated. All required one-hook projections below the top level are full. This accounts for every higher-excess term.

### Pure two-pair classes

At length twelve the two lowest copies $HCC,HDAA$ and all their admitted vertical strips give exactly 22, checked shape by shape. Their restriction follows from the [two compact minors](../../sp4_window_20261221/RANKS.md#remaining-ranks) and lowering. At length fourteen use the [full-boundary calculation](../../sp4_33_20261221/TRANSFER.md). For the twelve new degree-sixteen shapes select input columns by the intermediate horizontal shape $w$. Suppress the following values before solving.

| Output | Omitted $w$ |
|---|---|
| $FECB$ | $EDCB$ |
| $HCCB$ | $GCBB,HBBB$ |
| $GDCB$ | $GCBB$ |
| $FDDAA$ | $EDDA$ |

For each retained circle test, deleting the circle lands in the open space after crossing. The sum of these dimensions bounds the circle rank. All twelve bounds are attained, including 46 in 47 displayed rows at $IDAAA$. Cancel those unit pairs. At $FECB$ the unrestricted test had rank 93 on 94 rows. The selected calculation gives
$$
275-79=196,\qquad196-33=163,\qquad
\operatorname{rank}(\text{pure projection on the last kernel})=2.
$$
Only the kernel of the first 79 rows must lift here. On that kernel use the open projection together with the pure projection. Over the residue field each of the last 163 columns has an exact open part. Subtract its full boundary with the section and the homotopy term of the linked calculation. The residual rank two gives a joint minor of size $33+2$. Its lower bound holds over the rationals whether or not the 163 kernel vectors lift individually. Each of the other eleven shapes contributes one pure direction by the same test.

At degree seventeen a pure input comes from degree sixteen with fourth row at most one. The full one-pair ranks there were attained in the previous window. The pure classes therefore lift as restrictions. Apply the substitution inside $G$ by [rotate.cpp](rotate.cpp) and [two.py](two.py). The cut of a closed scalar uses the $D$ path and the intermediate auxiliary spin is that of the first inserted factor. The open ranks are one each at $FFE,GEE,GFD,GGC,HED,IDD,IEC,JDC,KCC$ except for two at $IEC,JDC$. At $HFC$ the rank is three. The four additional one-hook coordinates occur at $HED,IDD,IEC,JDC$. This exhausts the pure terms.

## Opposite bounds

At length twelve the three previous kernel classes $GBBB,EBBBB,CBBBBB$ and their vertical strips contribute $10+6+3=19$. At length thirteen the stable group is zero. At length fourteen subtract the [four-plane ranks](cartan.txt) from the universal dimensions for upper bounds on restriction. The new deficits are

| Missing rank | Shapes |
|---:|---|
| 1 | $JBBB,FFBB,FECB,FDDB,EEDB$ |
| 2 | $GBBBB,FCBBB,EDBBB,HCCB,GDCB$ |
| 3 | $ICBB,HDBB,GEBB$ |

For example at $FECB_{14}$ the bounds coincide,
$$
31+67+33+2=133=322-189 .
$$
At $EDBBB_{14}$ the 17 substitution columns reach five open and nine hook coordinates out of $7+9=16$. At $GFD_{16}$ they reach $47+55=102$, the whole identity space. At $FEE,EEEA,GEE,FFE$ in length fourteen the stable image exceeds the plane rank by one. There the full restriction rank follows from the constructed columns and the domain bound. All other even restrictions attain their domain bounds or the indicated deficits. The exact sequence gives every [finite dimension](data/sp4.json.gz).

## Proper products

After removing stable products only products of a length-eleven class with a quadratic hook fit. The connecting class of such a product is the product of the identity class with the same hook. Dually delete a closed hook, retaining multiplicities. [products.cpp](products.cpp) tests scalar quadratic deletion on open classes in the crossing kernel, modulo the earlier stable restrictions. The ranks equal the horizontal-strip counts. Positive quadratic deletion vanishes on these open columns. On a lift with one positive hook $BA$ it gives that hook's coefficient. Passing to the quotient at $GBBB$ supplies an independent column for each allowed $BA$ branch.

| Length-thirteen type | $GBBBB$ | $FCBBB$ | $EDBBB$ | $JBBB$ | $ICBB$ | $HDBB$ | $HCCB$ | $GDCB$ | $GEBB$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Scalar quadratic | 2 | 1 | 1 | 1 | 2 | 2 | 1 | 1 | 1 |
| $BA$ | 0 | 0 | 0 | 0 | 1 | 1 | 1 | 1 | 0 |

Subtract the vertical strips of the previous generators in the quotient by stable classes and proper products. The new generators at length thirteen are $FCBBB,EDBBB,GEBB$ once each. [shifts.py](shifts.py) verifies that the translated list fits every quotient exactly. For the separate dotted quotient use [the two individual parents and their intersection](../../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections).
