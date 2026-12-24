# All singlets at energy eight and left spin one

[Definition](README.md) · [Twenty-one pairings](MATCHING.md) · [Nine explicit completions](BIRTH.md) · [Physical index](INDEX.md) · [Verifier](census.py) · [Receipt](receipt.txt)

Use the $SU(4)$ ordered Leigh–Strassler complex with $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$. At $(E,J_L,J_R)=(8,1,0)$ the level is $j=2(E+J_L)=18$. The comparison uses [trace families regular in the colour dimension](TRACE.md), with the loop parameter $\hbar$ inverted. The finite cohomology has **797** dimensions. The image of higher-colour families has **403**. Of the remaining **394**, exactly **105** survive division by the span of proper products and spacetime translations. These are dimensions of quotients. They do not specify a preferred set of interacting operators or exclude every superconformal descendant.

| Charge conjugation | Before identities at colour parameter four | Four colours | Image | Outside |
|---|---:|---:|---:|---:|
| Negative | 166 | 547 | 166 | 381 |
| Positive | 247 | 250 | 237 | 13 |
| Total | 413 | 797 | 403 | 394 |

Using $797-413$ would miss the ten-dimensional kernel of evaluation in positive charge conjugation.

## The ordered matrix

Use the [letter grading](LEIGH.md#counting-the-full-spin-sector). The scalar slot counts are one for each scalar, two for each trace-dual fermion, three for the gauge antifield and zero for the ghost. Let $\Theta$ count these slots, $Y$ count letters, and $p$ count **each** type of dotted derivative at right magnetic weight zero. In a trace $Y$ still denotes the second scalar. At this level
$$
 \Theta=9-3p,\qquad 2J_L=9-Y-p,\qquad 0\le p\le3.
$$
The grade $Y+p$ increases by one under the supercharge. We need the maps $6\to7\to8$. On row $p$ the order-$r$ operation goes to row $p+r$ and consumes $3r$ scalar slots on its $r+1$ active letters. With $\hbar$ invertible, putting the factor $\hbar^p$ on every row removes the relative powers of $\hbar$. This invertible change of coordinates respects ordinary leading products. Dividing out the [common nonzero tree and triangle factors](RELATION.md#how-to-check-the-matrices) by row weights gives the rational matrix used below.

In grade seven the three largest slot counts on each word sum to at most five. At $p=0$ there are four spectators of at least one slot. At $p=1$ the three spectators can contain at most two zero-slot ghosts. At $p\ge2$ there are at most three slots in total. Thus $Q_2$ vanishes. At $p=0$ even an active quadruple leaves at least three spectator slots, excluding $Q_3$. The outgoing matrix $D$ with inputs $u_p$ has components
$$
 (D u)_0=D_0u_0,\qquad
 (D u)_p=D_0u_p+D_1u_{p-1}\quad(1\le p\le3),
$$
where $D_0$ is the rational split and $D_1$ the ordered triangle.

The incoming map in grade six **does** require the direct two-loop term. From $p=0$ six slots are needed on the triple. Its three spectators are undifferentiated scalars. The two outputs are ghosts with two derivatives each, with the [invariant contraction](FAN.md#one-output-tensor) of two spin-one representations. Projecting the product of their two magnetic-zero components to spin zero spans these contractions for all trace placements.

The split on this projected subspace is injective. In the same rational coordinates the equation
$$
 D_0 D_2=-D_1^2
$$
therefore determines $D_2$ uniquely. The other term $D_2D_0$ vanishes on account of the grade-seven bound. [The calculation](ordered18.py) checks existence on every column and the rank of the split of the result, **99** both before and after finite identities. It uses nilpotence of the ordered kernel. The [separate path calculation at level 14](FAN.md) gives an independent instance of this mechanism.

The incoming part ending at $p=3$ can be omitted after accounting for its diagonal rank. At that row grade seven has zero classical cohomology. A linear combination of inputs whose earlier outputs cancel therefore ends in a classical boundary, by nilpotence. The code checks that the incoming rank including the direct action equals the sum of the tree and induced first ranks. The number 99 measures an action on cochains. No incoming second pair follows from it.

## Trace identities and spin

Charge conjugation $\mathsf C$ transposes matter letters and gives negative transpose on the gauge antifield and ghost. Reversing a trace containing $k$ odd letters includes $(-1)^{k(k-1)/2}$. The perturbative phase is the triple of numbers of scalars minus corresponding dual fermions modulo three. Its possibilities are $(0,0,0),(1,1,1),(2,2,2)$ and the six permutations of $(1,2,0)$.

[The word calculation](traces18.py) takes the desired sign of $\mathsf C$ and identifies dotted exchange with $(-1)^p$. Exchange at weight zero in spin $l$ acts by $(-1)^{p+l}$, as follows by factoring out $p-l$ antisymmetric pairs. This leaves only even spins. Quotient by the image of two lowerings $J_-^2$ from magnetic weight two. It reaches every remaining nonzero spin and leaves the singlets. Equivariance makes these quotients equivalent to orthogonal projections for computing ranks.

A four-colour identity is obtained by antisymmetrizing five defining colour lines, with arbitrary words along the paths and arbitrary spectator traces. Each permutation carries its sign and the extra sign of reordering odd blocks. The calculation adds independent columns until the dimension equals the [independent permutation count](INDEX.md#counting-the-colour-invariants). This proves completeness in every row without assuming independence of the generated relations.

## Why specializing the colour works

Write $U$ for universal words with colour parameter specialized to four, $I$ for the identities at four colours and $F=U/I$ for the evaluated complex. A cycle in $U$ need not in general be the value of a regular family. Here **every grade-seven solution**, also for each truncation starting at $p=0$, extends regularly.

Give a $k$-trace basis vector at row $p$ the weight $(4/N)^k(N/4)^p$ at colour parameter $N$. By [traceless completeness](COLOURS.md#why-the-ranks-stabilize) the split is constant and each triangle is affine in $N^{-2}$. In these bases write the matrix as
$$
 D+tB,\qquad B=D(8)-D(4),\qquad
 t=\frac{N^{-2}-4^{-2}}{8^{-2}-4^{-2}},
$$
where $D=D(4)$. [The program](ordered18.py) checks the difference at $N=5$ is $12B/25$ and applies the following exact test, with outputs taken modulo the spin relations.

Take independent images spanning $B\ker D$. For each corresponding $x\in\ker D$ solve $Dw=-Bx$ and check $Bw\in B\ker D$. Subtracting an element of $\ker D$ from $w$ then gives $Bw=0$. Consequently
$$
 (D+tB)(x+t w)=0.
$$
An element of $\ker D\cap\ker B$ already gives a constant solution. This proves extension of the whole kernel over rational functions regular at four. It also excludes any additional obstruction from changing the colour parameter in the tests below.

## Computing the image

Write $\pi:U\to F$ for evaluation, with $D_U,D_F$ the outgoing matrices. Every finite boundary is the projection of a universal boundary, since the incoming cochains have word lifts. Thus at grade seven the quotient of finite cohomology by the image is
$$
 \frac{\ker D_F}{\pi\ker D_U}
 \ \simeq\
 \frac{D_U U^7\cap I^8}{D_U I^7}.
$$
Map a cycle to the differential of any word lift. The kernel consists exactly of the cycles admitting a closed lift. Write $r_U,r_F,r_I$ for the ranks of $D_U,D_F,D_U|_{I^7}$. The dimension on the right is $r_U-r_F-r_I$. In the table a string of three digits denotes a phase. The $120$ rows are per permutation.

| $\mathsf C$ | Phase | $r_U$ | $r_F$ | $r_I$ | Incoming in $U,F$ | $H^7(U)$ | $H^7(F)$ | Outside |
|---|---|---:|---:|---:|---|---:|---:|---:|
| $-$ | $000$ | 1633 | 1246 | 335 | 1124, 1042 | 18 | 70 | 52 |
| $-$ | $111$ | 1956 | 1551 | 346 | 985, 940 | 30 | 89 | 59 |
| $-$ | $222$ | 1294 | 1045 | 231 | 610, 562 | 10 | 28 | 18 |
| $-$ | $120$ | 1629 | 1283 | 304 | 904, 846 | 18 | 60 | 42 |
| $+$ | $000$ | 1526 | 1185 | 341 | 918, 843 | 22 | 21 | 0 |
| $+$ | $111$ | 1860 | 1502 | 351 | 889, 838 | 48 | 52 | 7 |
| $+$ | $222$ | 1364 | 1071 | 293 | 550, 507 | 15 | 15 | 0 |
| $+$ | $120$ | 1586 | 1256 | 329 | 784, 728 | 27 | 27 | 1 |

## Testing the leading term

Keep the undotted projection modulo finite trace identities and incoming tree boundaries. Write $Z$ for the projection of **final finite survivors**, $M_i$ for the projection of universal solutions through row $i$, and $P$ for the projection of proper products of final finite survivors. [The two tests](products18.py) are
$$
 \dim(Z+M_i)-\dim M_i,\qquad
 \dim(Z+M_i+P)-\dim(M_i+P).
$$
Only the required accuracy of the ancestor changes. The finite states and the products stay fixed.

| $\mathsf C$ | Phase | $\dim Z$ | Outside through tree, first, second | After also removing products |
|---|---|---:|---|---|
| $-$ | $000$ | 42 | 30, 30, 30 | 6, 6, 6 |
| $-$ | $111$ | 54 | 28, 30, 35 | 9, 9, 13 |
| $-$ | $222$ | 27 | 18, 18, 18 | 9, 9, 9 |
| $-$ | $120$ | 40 | 25, 26, 27 | 8, 8, 9 |
| $+$ | $111$ | 5 | 1, 3, 4 | 0, 2, 3 |
| Total with permutations | | 368 | **227, 237, 249** | **72, 74, 85** |

The other positive-sign projections vanish. A missing later row repeats the preceding test. Row three gives no further change. These are extension tests on a projection. In particular the increases $249-237=12$ and $85-74=11$ count **surviving** directions. The [explicit sources](MATCHING.md) exhaust both increases.

## Removing all proper products

A proper marked product has at least two positive-level surviving factors. A positive contact correction adds both dots. For the undotted projection only ordinary products can contribute. Binary splits of length seven have lengths $2+5$ or $3+4$, and grouping covers iterated products. The possibilities for the factors are determined by nine slots. For each pair $(\Theta,Y)$, [the lower calculation](products18.py) solves the ordered equations with every correction allowed, and removes identities and all tree boundaries on the undotted row.

| $(\Theta,Y)$ | $(2,2)$ | $(3,2)$ | $(4,2)$ | $(3,3)$ | $(4,3)$ | $(5,3)$ | $(4,4)$ | $(5,4)$ | $(6,4)$ | $(7,5)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Universal leading image at four | 6 | 0 | 0 | 2 | 3 | 3 | 27 | 3 | 1 | 21 |
| Finite leading image | 6 | 0 | 0 | 2 | 3 | 3 | 27 | 9 | 2 | 45 |

The factors with zero complementary space can be omitted. Two universally closed inputs give a closed universal marked product at colour parameter four, hence an extending output by the regularity proof. The largest possible product contribution outside the image is therefore
$$
 6(45-21)+3(9-3)+2(2-1)=164.
$$
The leading test attains this bound, $249-85=164$.

This equality is important for the **dotted** calculation. Choose a basis of each lower leading space adapted to the universal image. Subtract the chosen completions and the boundary of a lifted primitive from any other completion with the same leading class. Its remainder starts later. By bilinearity the only products still to count beyond the universal image and the 164 independent columns have a factor starting later. Indeed no combination of the 164 can have zero leading class modulo the image. This argument allows cancellation and division by $\hbar$. It requires no choice of contact terms on the 164 representative products beyond their leading value and the marked chain identity.

## The two later contributions

For a cut after row $p$, let $T$ now denote all input coordinates strictly after the cut. Projecting the quotient to the retained rows gives
$$
 \frac{D_U U^7\cap I^8}{D_U I^7+(D_U T\cap I^8)}.
$$
A finite cycle with zero projection has a lift in $T$ up to identities. Conversely the two terms in the denominator give exactly those identifications. The dimension subtracted from $r_U-r_F$ is
$$
 \operatorname{rank}(D_U|_T)-\operatorname{rank}(D_F|_{\pi T})
 +\dim\frac{D_U I^7+D_U T}{D_U T}.
$$
Adding the differentials of word lifts of translated and product columns to this denominator gives their successive rank gains. A derivative contributing on row $p$ can be taken from a parent of the same length with dots $(p,p-1)$ by right-spin covariance. For products beginning on that row enumerate all splits of the slots and dots and multiply the leading terms of closed factors. The first dotted row has no missing earlier product combinations by the preceding independence argument. The second dotted row is already exhausted by translations, so a cancellation on the first dotted row cannot increase the count.

| First visible row | Outside | Removed by translations | Further proper products | Remaining |
|---|---:|---:|---:|---:|
| $p=0$ | 249 | 0 | 164 | 85 |
| $p=1$ | 142 | 69 | 53 | 20 |
| $p=2$ | 3 | 3 | 0 | 0 |
| $p=3$ | 0 | 0 | 0 | 0 |
| Total | 394 | 72 | 217 | **105** |

All ranks are over the rationals after the indicated trace phases. The [replay](verify.py) checks the matrices, correction freedom, product spans and the dual certificates. The [physical test](INDEX.md) uses different inequalities and makes no identification of a particular primary with one of the 105.
