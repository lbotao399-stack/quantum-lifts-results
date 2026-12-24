# A second-order failure of extension fixed to one line at third order

[Definition](README.md) · [Four colours](BIRTH.md) · [Six colours](SIX.md) · [The third partner](THIRD.md) · [Scalar backgrounds](LOCUS.md) · [Verification](level26/verify.py)

Consider the $\mathcal N=1$ cubic interaction $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$ at $SU(8)$. At energy and spins $(E,J_L,J_R)=(12,1,0)$, level $j=2(E+J_L)=26$, there are **three independent primitive quantum fortuitous directions** of the following form. Take $A$ to be the trace dual paired with $X$, $t_X=\operatorname{Tr}X^2$ and $O_X=-\operatorname{Tr}(X^2AXA)$ as at [six colours](SIX.md). Use ordinary defining traces. The undotted leading term is
$$
 \boxed{
 t_X O_X\Big[
 88\big(\operatorname{Tr}(XYXZ)-\operatorname{Tr}(XY)\operatorname{Tr}(XZ)\big)
 -3t_X\operatorname{Tr}(YZ)\Big].}
$$
Cycle the distinguished flavour $X$ through $X,Y,Z$. The characters under the three independent cube roots of unity are the permutations of $(2,1,1)$, so the three directions are independent. Each has negative charge conjugation and is even under exchange of the two other flavours.

Write $u$ for $t_XO_X$ times the trace difference in parentheses and $v=t_X^2O_X\operatorname{Tr}(YZ)$. Three different questions have three different answers.

| Test on the span of $u,v$ | Through the first equation | Through the second | Through the third and final |
|---|---:|---:|---:|
| Dimension admitting a solution before identities at colour parameter eight | 2 | 1 | 0 |
| Dimension admitting a solution in eight colours | 2 | 2 | 1 |
| Finite leading combinations surviving the test | Both | Both | $88u-3v$ |

The surviving line **first loses every ancestor at order two**. Both $u$ and $v$ separately have a nonzero third differential. The line is independent of all proper products of surviving states and of spacetime translations. Primitivity has this meaning throughout. The result concerns the [ordered complex and the specified trace comparison](TRACE.md).

## Two lower equations and a final cancellation

Use $P_X$ for the [level-14 partner](BIRTH.md#what-happens-to-the-two-factors) of $O_X$, $P_{22}=12D_S-11D_{S(X)}+8D_G$ for the [three derivative placements](THIRD.md#the-two-independent-derivative-combinations), and $c_0,c_1$ for the original common factors of the [tree and triangle](RELATION.md#how-to-check-the-matrices). Superscript $U$ means before the eight-colour identities at the same value of the colour parameter. The second differential acts on classes after the first differential has been taken.

For either $J=\operatorname{Tr}(XYXZ)$ or $J=\operatorname{Tr}(XY)\operatorname{Tr}(XZ)$, the [exact solve](level26/eight.py) gives
$$
 \begin{aligned}
 d_2^U[t_XO_X J]&=\frac{32}{3}\frac{c_1^2}{c_0}[t_XP_X J],\\
 d_2^U[v]&=0,\qquad
 d_3^U[v]=-768\frac{c_1^3}{c_0^2}[P_{22}\operatorname{Tr}(YZ)].
 \end{aligned}
$$
Both second targets are independent before identities. They are **still independent in finite tree cohomology**. In eight colours their difference is a first image. Their common class after taking the first differential is nonzero. Thus $d_2[u]=d_2[v]=0$. Neither of the two monomials of $u$ passes this test separately.

At the final row in eight colours,
$$
 \begin{aligned}
 d_3[v]&=-768\frac{c_1^3}{c_0^2}[P_{22}\operatorname{Tr}(YZ)]\ne0,\\
 d_3[u]&=-\frac{288}{11}\frac{c_1^3}{c_0^2}[P_{22}\operatorname{Tr}(YZ)]
        =\frac{3}{88}d_3[v],\\
 88\left(-\frac{288}{11}\right)-3(-768)&=0.
 \end{aligned}
$$
For any positive Hermitian metric on this last page and complex coefficients $\alpha,\beta$,
$$
 \big\|d_3[\alpha u+\beta v]\big\|^2
 =\left|\tfrac3{88}\alpha+\beta\right|^2\big\|d_3[v]\big\|^2 .
$$
The partner can remove one independent linear combination. A radial interpretation of this equation needs an identification of the page with the physical supercharge and its inner product. No anomalous dimension or exact finite-coupling norm is inferred here.

The relative minus sign in $u$ also has a [local explanation](LOCUS.md#two-quantum-tests-on-the-same-background). At rank one in $X$, the traces $\operatorname{Tr}(XYXZ)$ and $\operatorname{Tr}(XY)\operatorname{Tr}(XZ)$ coincide. After removing the extending product, **each** term has a nonzero cohomology class near an explicit fully broken vacuum. Their difference has none there. Both $u$ and $v$ with that product removed are supported at $X=0$. The third equation distinguishes operators with this same restriction.

## Repeating the spectator flavour

Replace $Z$ by $Y$ in the two formulas defining $u,v$, keeping the three-flavour theory and all its other possible corrections. Now $X,Y$ have the same phase. Take both signs for their exchange. In either sign the finite second differential again vanishes on both projected expressions. The two third images are **independent** in each sign.

| Spectators | Rank on the two finite second targets of the monomials of $u$ | Rank of the finite third map on $u,v$ | Surviving dimension |
|---|---:|---:|---:|
| Distinct, even exchange | 1 | 1 | 1 |
| Equal, even exchange of active flavours | 1 | 2 | 0 |
| Equal, odd exchange of active flavours | 1 | 2 | 0 |

Taking the three choices of the omitted flavour and both exchange signs removes six would-be directions obtained from the trace differences at order two. The six corresponding $v$ directions also lift. One cannot substitute $Z=Y$ into a cohomology computation at distinct flavours and assume the result remains closed.

This completes the [six bilinear tests](SUPPORT.md#the-spectator-experiment) on $t_X^2O_X$ in eight colours. A bilinear containing $X$ admits an extending completion. The other three, $\operatorname{Tr}Y^2,\operatorname{Tr}Z^2,\operatorname{Tr}(YZ)$, all give nonzero third images when used alone.

## The complete correction space

Let $p$ count the derivatives of each dotted sign. The numbers of scalar slots, input letters and output letters are $13-3p,11-p,12-p$. Both phase patterns require at least four slots, excluding $p=4$. Every ghost takes at least one dot. At $p=0,1,2$ the number of slots above one per non-ghost letter is at most two. At $p=3$ only four slots are left. Consequently no three active letters can supply six slots for $Q_2$ and no four can supply nine for $Q_3$. The second and third differentials are induced by successive first corrections. For a case needing a direct $Q_2$ term see [the three-colour Yang–Mills pair](PAIR.md).

For the rational tree split $D_0$ and triangle $D_1$, the correction coefficients $u_1,u_2,u_3$ for a leading column $u_0$ have the respective factors $\hbar^p(c_1/c_0)^p$. At each row take
$$
 D_0u_0,\qquad D_1u_0+D_0u_1,\qquad D_1u_1+D_0u_2,\qquad D_1u_2+D_0u_3.
$$
The first nonzero residual after all earlier freedoms are removed is the obstruction. Coefficients of the two named columns are retained through every solve. A common rescaling of a correction column is harmless. Independently rescaling different leading words would change the answer.

The [word calculation](level26/spaces26.py) includes all scalar flavours, all three duals, the gauge antifield and every relative ghost jet. It uses zero dotted weight with sign $(-1)^p$ under the dotted flip. Higher even spins retained in this projection cannot cancel a singlet, since the maps commute with the dotted rotation group. Counts below refer to this projection. For repeated flavours the code cycles the labels so the active pair is $Y,Z$, with phase $(0,2,2)$.

| Calculation | Distinct | Equal, even | Equal, odd |
|---|---:|---:|---:|
| Undotted tree input | 127,363 | 126,932 | 125,361 |
| Incoming, outgoing tree ranks | 68,047, 59,010 | 67,250, 59,218 | 66,082, 58,871 |
| Undotted tree cohomology before identities | 306 | 464 | 408 |
| First rank before identities | 118 | 181 | 212 |
| First correction tree cohomology before identities | 429 | 519 | 407 |
| Rank of correction columns on rows two and three together | 95,418 | 83,940 | 83,814 |
| Including all first correction tree cycles | 95,613 | 84,195 | 83,988 |
| First correction output identities | 734 | 660 | 648 |
| Splits of first correction input identities | 302 | 283 | 263 |
| Additional first correction primitives | 47 | 46 | 38 |
| Second correction output identities | 27 | 21 | 17 |
| Last correction output identities | 0 | 0 | 0 |

For a prescribed universal tree cycle the first corrections can be reduced modulo universal tree boundaries. Subtract the full differential of a primitive to move any compensating terms to the later rows. For a finite solution the first correction output may be an identity. Take a complement to splits of input identities in this space. In the distinct sector the $734-302=432$ remaining identities give exactly 47 independent combinations in the tree image. Solve for their primitives. Adjoin their triangle images and the 27 second correction output identities after the [two final rows](level26/blocks26.py) have been eliminated.

There is a useful extra check. If the first correction equation is required to hold before identities, the last two rows alone can make the distinct-flavour second obstruction vanish. With this requirement the third test has **rank two** on $u,v$. Reaching the final line requires allowing a first correction which itself uses an eight-colour identity.


## How many directions change in this comparison?

Start with all undotted **universal tree classes**. Take their universal first kernel, then allow the finite correction space in the preceding calculation. In the table, the rank in the first numeric column is computed before identities. The next three columns are ranks in the common residual space after removing universal correction freedoms. The final column also allows undotted classes with a universal tree ancestor which pass their first test only at finite colour.

| Sector and depth | Universal obstructions | Finite corrections | With universal first kernel | Also with new first solutions |
|---|---:|---:|---:|---:|
| Distinct, 2 | 27 | 65 | 91 | 91 |
| Distinct, 3 | 28 | 67 | 94 | 94 |
| Equal even, 2 | 53 | 60 | 112 | 114 |
| Equal even, 3 | 54 | 63 | 117 | 119 |
| Equal odd, 2 | 21 | 51 | 71 | 71 |
| Equal odd, 3 | 22 | 54 | 76 | 76 |

For distinct flavours $27-(91-65)=1$ and $28-(94-67)=1$. Of the $306-118=188$ universal first survivors, 160 solve the final test before identities at parameter eight and 161 solve it in eight colours. The boxed expression accounts for the full difference. For equal flavours the final differences are $54-(117-63)=0$ and $22-(76-54)=0$. The two new first solutions in even exchange both fail by the next row. This comparison uses a specialized parameter before trace identities. It does not count all finite classes without tree ancestors or assert that every specialized solution is regular as colour varies.

## Changing the ancestor

A change by a finite incoming tree boundary can be lifted to a full universal boundary by lifting its primitive. No positive shift reaches the undotted term. It remains to consider every undotted input identity. A change preserving universal tree closure has to be a tree cycle inside those identities.

| Undotted test | Distinct | Equal, even | Equal, odd |
|---|---:|---:|---:|
| Identities at length ten | 102 | 110 | 103 |
| Rank of their splits at length eleven | 99 | 105 | 96 |
| Identities at length eleven | 525 | 501 | 477 |
| Rank of their splits at length twelve | 426 | 396 | 381 |

In particular $525-426=99$. Every tree-closed change in the identities is already a universal boundary. The nonzero universal second obstruction of $88u-3v$ cannot be removed in this way. A colour-regular solution would specialize to one of the excluded solutions. In the other direction the [first-order lift of the common factor](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) and its marked products with scalar traces give a regular solution through order one. The order of failure is therefore exact.

## Excluding products

Use the undotted term, as in [the six-colour argument](SIX.md#excluding-products-of-lower-survivors). A translation and any positive correction to the product have dots. Even after division by powers of $\hbar$, any undotted coefficient of a product must be a sum of undotted products of individually completable coefficients. This follows by separating the series according to dotted order minus the exponent of $\hbar$, which the equations preserve. The same observation applies to ancestors with a pole in $\hbar$.

Group a proper product into two factors of lengths adding to eleven. For length at most seven even the longest output has at most eight letters, so any solution already solves the equations before identities at parameter eight. Pure scalar inputs close universally. Otherwise the possible short factors at lengths two and three give six scalar bilinears, two scalar cubics and three one-dual classes. Match their phases and charge conjugations to the required totals. The [lower calculation](level26/lower26.py) tests the seven possibilities for the long factor up to permutations. Here $\Theta$ is its scalar slot count.

| $\Theta$, length | Phase | Charge conjugation | Last tested row | Output identities | Combinations admitting a preimage | Additional leading directions |
|---|---|---|---:|---:|---:|---:|
| 11, 9 | 011 | $-$ | 2 | 57 | 6 | 0 |
| 11, 9 | 122 | $-$ | 2 | 42 | 3 | 0 |
| 11, 9 | 200 | $-$ | 2 | 45 | 6 | 0 |
| 10, 8 | 100 | $+$ | 0 | 18 | 0 | 0 |
| 10, 8 | 100 | $-$ | 0 | 0 | 0 | 0 |
| 9, 8 | 111 | $+$ | 0 | 6 | 3 | 3 |
| 9, 8 | 201 | $+$ | 0 | 6 | 5 | 5 |

For length nine reduce all output identities by the three block columns through order two. For each dependency remove arbitrary corrections and leading changes by an input identity. The excess is zero. For length eight the tree output is the only possible source of identities. Every solution with a universally closed leading word already satisfies all its later equations before identities, since those outputs have length at most eight.

It suffices to include **all eight** possible additional products from the last two lines, whether or not the long factors actually survive. Multiply the first three by $\operatorname{Tr}(XYB-XBY)$ and the last five by $\operatorname{Tr}(XYA-XAY)$, where $B$ is the dual of $Y$. Exchange of $Y,Z$ gives the same projected test. Adjoining these products to the 426 remaining undotted identities raises the tree split rank to 432. Both remaining dependencies have a universal solution even through the third equation at parameter eight. They cannot cancel the second obstruction. All other products have a universal solution through the required second equation by the marked chain identity. This proves primitivity.

## Reproduction

From this directory run

~~~sh
python3 -B level26/verify.py
~~~

This separate larger calculation checks the [parent manifest](inputs.sha256) and [seven additional files](level26/inputs.sha256). It recomputes the [recorded ranks](level26/receipt.txt) without a matrix cache. Append `mixed`, `even` or `odd` to run just one projection.

The [identity calculation](level26/relations26.py) uses the signed fundamental trace relation on nine defining lines. For every orbit of letter multisets the required dimension is computed from the permutation character with the stabilizer of that multiset. The sum must agree with the unrestricted character difference. A modular minor of a linear projection can certify independence up to this upper bound. Only the original integer columns are used in the subsequent solves. The coefficient probes on the identity space have full rational rank. The [sparse elimination](level26/exact26.py) proposes kernel vectors on a subset of rows and verifies every vector on **all** coordinates. A failed relation supplies additional separating rows. No field sampling or floating-point rank decision is used.
