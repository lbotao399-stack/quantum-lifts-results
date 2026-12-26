# The scalar module at nine orthogonal colours

[Question](../../../DRESSING_TEST.md) · [Current and induction](../CURRENT.md) · [Rational rows](MARKS.md) · [First action](FIRST.md) · [Replay](checks.txt)

For $SO(9)$ the ten components at level 30 generate the same module under scalar multiplication as for [eight symplectic colours](../README.md). Here we divide by the linear span of marked products over the Laurent field of the formal loop parameter $\hbar$ in the [ordered relative theory](../../../README.md). At level $30+4k$ the dimension of the products in this quotient is 10 for $k=0$ and $3\binom{2k+4}{2}$ for $k\ge1$. The two calculations use different leading Taylor types and different quantum operations.

For a scalar polarization $v$ write $X_v$ for the scalar and $P_4(v^3)$ for the corresponding component of the level-30 multiplet, with the common fourth determinant factor omitted. By the [current argument](../CURRENT.md#the-only-new-relation-to-test) the remaining test is
$$
 P_4(v^3)\big((\operatorname{Tr}X_v^2)^2-2\operatorname{Tr}X_v^4\big)=0
$$
in the quotient. A first action on trace identities is needed in the orthogonal calculation. We determine its rank over the rationals.

## The two relevant terms

Use transposed Taylor rows $A=1,B=2,\ldots$ and subscripts for length. The conserved highest triple $(11,4,4)$, excess $2J_L=2$ and right spin zero permit only the lowest labels
$$
 KDD_{17},\qquad JCCB_{16},\qquad IBBBB_{15}
$$
by the [strip rule](../README.md#the-classical-bound-at-level-38). The orthogonal primitive starts at $FCCB_{12}$. Either scalar multiple starts at $JCCB_{16}$ with the four extra boxes in row one. Its bare length plus loop order is sixteen. Thus only the last two labels can contribute to the comparison.

Let $C$ be the universal trace complex, $I$ its ideal of identities at nine colours and $H^Y$ the cohomology of the classical split $Q_0$ at length $Y$. Universal classes lift by protected traces and translated products, and have even length. Call their leading finite images stable. The exact sequence of $I\to C\to C/I$ gives the following spaces and maps:
$$
\begin{aligned}
 H^{16}(C/I)_{JCCB}/\mathrm{stable}&\simeq H^{17}(I)_{JCCB},\\
 H^{15}(C/I)_{IBBBB}&\simeq
 \ker\big(H^{16}(I)_{IBBBB}\longrightarrow H^{16}(C)_{IBBBB}\big),\\
 H^{16}(C/I)_{IBBBB}&\simeq
 \operatorname{coker}\big(H^{16}(I)_{IBBBB}\longrightarrow H^{16}(C)_{IBBBB}\big).
\end{aligned}
$$
For the third equality we use $H^{17}(I)_{IBBBB}=0$, proved below.

## Bounds from opened edges

Use the [nine-colour identity resolution](../../../../so9_window_20261221/RANKS.md#resolution-and-upper-bounds) in the dual. A transposed diagram of degree $d$ at length $Y$ has $p$ odd ends on $10+p$ paths and excess $q$ in its closed positive hooks, with $Y=d-p-q$. We need $p+q\le1$, together with the outgoing tests on this part. Here $Y-10\le8<10$. The [exact resolution](../../../../so11_window_20261220/RESOLUTION.md) and its unit-pivot arguments apply at both 251 and 239. The symmetric groups on at most 36 endpoints, all endpoint shift projectors, the opening contraction and the packet splittings have unit denominators. The lower-degree bases use the [saturated tables](../../../../so9_window_20261221/RANKS.md#saturation).

First keep only open paths and closed scalar circles. The independent spin counts and the two endpoint calculations give

| Type | $p=0$ | $p=1$ | $p=2$ | Cut rank from 0 at least | Cut rank from 1 at least | Left at 1 at most |
|---|---:|---:|---:|---:|---:|---:|
| $JCCB$ | 6277 | 37329 | 96477 | 6266 | 31061 | 2 |
| $IBBBB$ | 238 | 1915 | 4497 | 238 | 1661 | 16 |

The cut from zero at $JCCB$ needs only the lower bound 6266. The full column rank at $IBBBB$ proves the required vanishing at length 17. [ranks.cpp](ranks.cpp) removes the preceding pivot rows before taking the second rank. In the large test it retains 31,127 output coordinates and adds each omitted row to three retained ones with specified coefficients. The hook columns below undergo exactly the same row operation. No kernel of that smaller matrix is used as a cycle.

At $p=0,q=1$ the available coefficients are as follows. Each shape multiplies one hook with the indicated first row and one extra slot. Every coupling has multiplicity one. [ranks.py](ranks.py) checks completeness using the cyclic character, including the older scalar multiplicities.

| Type | Lower shapes in order | Hook first rows | Multiplicities |
|---|---|---|---|
| $JCCB$ | $ECC,GCC,FCCA,ICC,HCCA$ | $6,4,4,2,2$ | $1,1,1,1,1$ |
| $IBBBB$ | $FBBB,GBBA,GBBBA,HBBB,IBBA$ | $4,4,2,2,2$ | $2,1,2,7,4$ |

For $JCCB$ the five hooks add at least two pivots to the 31,061. The first two columns on the two reported rows at 251 have determinant $24\cdot87-102\cdot120=-10152$, a unit. Consequently
$$
 \dim H^{17}(I)_{JCCB}\le 37329+5-6266-31061-2=5,
 \qquad
 \dim H^{16}(I)_{IBBBB}\le1915+16-238-1661=32 .
$$
Both are bounds for the total complex. Adding more outgoing equations can only lower them.

## Four first state images

The universal dimension at $IBBBB_{16}$ is 35. The [four rational annihilators](MARKS.md) bound the rank from $H^{16}(I)$ by 31. We check the other inequality and the first images at once.

Use the [exterior-pair substitution and contraction](../../../../so9_sp4_33_20261221/FIRST.md#length-fourteen) at length sixteen. Remove a vertical pair from $IBBBB$, reinsert one slot, and apply the substitution on the resulting scalar duals. [products.cpp](products.cpp) evaluates 39 such tests. Retain the 16 one-hook coordinates and 16 coordinates on the open and scalar projection after the two cuts. These projections on restrictions are well-defined without assuming saturation of the second cut. The full rank 238 of the first cut permits a section annihilating its whole image over the localized rationals. No higher hook can occur in this degree at this length.

In the same columns evaluate multiplication of the [first state image at $DBBB_{10}$](../../../../so9_sp4_window_20261221/FIRST.md#two-degree-eleven-sources-of-length-ten) by the remaining hooks and scalar factors. The five product rows use the lower scalar channels $DBBB,FBBB,EBBBA,DBBBB,HBBB,GBBBA$ whenever the hook coupling exists. Include total translations through $HBBBB$ and $IBBBA$ by contracting the extra slot and reinserting a singleton. The program checks that contraction separately by the ratio of the numbers of standard tableaux. The classical product and translation rules for the first differential $d_1=[Q_1]$ make every one of these seven evaluations a first image.

| Rows included | Rank |
|---|---:|
| Restriction to identities | 31 |
| With the five product rows | 33 |
| With the two total translations as well | 35 |

The 31 restriction pivots attain the rational upper bound. The kernel therefore lifts, and the seven rows have **exactly four** independent values on it. Equivalently the restriction and the joint minors together with the four rational annihilators force all these ranks. This gives
$$
 \dim H^{16}(C/I)_{IBBBB}=35-31=4,\qquad
 \operatorname{rank}\big(d_1:JCCB_{16}\longrightarrow IBBBB_{16}\big)=4 .
$$
The source label is unique by the [Taylor rule for first arrows](../../../../so9_sp4_33_20261221/FIRST.md#the-76260-first-pairs). Stable classes have completed lifts and give zero under this map.

The [rank-three coefficient](../../README.md#a-coefficient-that-detects-products-at-every-rank) of the primitive times the quartic is a unit times $2P_3(v)x(v)^6$, with $x$ the scalar triple on the free plane. At order zero this is already outside the stable image. Indeed the adjacent restrictions on the primitive are units, and the projection at rank three kills marked expressions. The product is a regular cycle. It supplies a fifth direction independent of the four sources. Thus
$$
 \dim H^{17}(I)_{JCCB}=5 .
$$
Only one direction at $JCCB_{16}$ outside the stable image can be first-closed.

## The odd correction

The [transposed first action](FIRST.md) proves
$$
 \operatorname{rank}\big([Q_1]:H^{16}(I)_{JCCB}\longrightarrow H^{16}(I)_{IBBBB}\big)\ge1 .
$$
Its image is in the kernel of the universal projection since universal classes lift. The earlier bounds give dimension at most $32-31=1$ for this kernel. Thus the action has rank one, $\dim H^{16}(I)_{IBBBB}=32$, and $H^{15}(C/I)_{IBBBB}$ has dimension one.

Here is why this direction cannot give an independent scalar product. Choose a closed identity $A$ at $JCCB_{16}$ with $[Q_1A]\ne0$. In the universal theory lift $A$ to a regular cycle by adding to a marked combination a full boundary lifting the required classical boundary. Write the result $A+\hbar A_1+\cdots$. Then
$$
 Q_0 A_1=-Q_1 A,\qquad [A_1\bmod I]\longmapsto -[Q_1A]
$$
by the connecting map. On finite specialization the cycle is divisible by $\hbar$ on cochains. After division its class is in the Laurent marked span and its leading coefficient spans the entire odd space. This includes the possibility of an incoming boundary after division, as in the [relative division criterion](../../../../relative_division_20261223/README.md). This test alone does not distinguish a new divided marked state from an incoming state pair.

## Exhaustion

The two scalar products have dependent leading terms modulo stable by the rank-four first differential. Subtract a completed stable lift and a full boundary to remove that leading difference. Any first remaining reduction modulo the saturated marked span is killed by the classical reverse Taylor substitutions. Indeed their corrected versions kill the primitive in the quotient by the absence of lower classes, are derivations and kill the scalar factors. The subtracted expressions stay in the marked span. This is the [two-substitution argument](../../../../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) on whole Taylor modules before any level cutoff.

The only possible later lowest label is $IBBBB_{15}$. The preceding divided cycle removes its entire leading space. There is no permitted label at length at most fourteen. The scalar products are consequently dependent to every order in the quotient. Their one-plane coefficients are in the ratio $4:2$, giving the claimed relation. The [all-degree induction](../CURRENT.md#from-degree-two-to-every-degree) now applies to both groups.

## Replay

Use the [window dependencies](../../../window/CHECKS.md) with Python 3.11 or later, python-flint, a C++20 compiler, zlib and BLAS. In this directory run with assertions enabled

~~~sh
for name in ranks series boundaries transfer; do
    echo "$name.py"
    python3 -Bu "$name.py" | grep -v ' CPU seconds ' | sed -E 's/[[:blank:]]+$//'
done
~~~

[checks.txt](checks.txt) records the deterministic output. The filter removes local build paths, timings and memory usage from standard output. The other three programs read only portable integer coefficients. They need no saved elimination matrices.
