# Physical product ranks at sufficiently weak nonzero coupling

[Physical coefficients](PHYSICAL.md) · [Formal extension theorem](RANK.md) · [Allowed inputs](cusp.py) · [Independent replay](cusp_replay.py) · [Minors](cusp-receipt.txt)

## Conditional result

Along a fixed weak ray, include every homogeneous local charge through the indicated level $j=2(E+J_L)$, with radial energy $E$ and left spin weight $J_L$. Use ordinary vector-space dimensions, including the unit. Use the physical short operator product defined by the constant term of the separated cohomological operator product expansion. Take all polarized scalar trace multiplets with their compatible descendants. Under the physical inputs below the dimensions for **every sufficiently small nonzero** $g_{\rm YM}$ are

| Theory | Through $j$ | States on the bound | Rank at the limiting graph | Extra product directions | Physical product rank | Quotient |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 30 | 15,945,940 | 15,945,499 | 0 | 15,945,499 | 441 |
| $SU(3)$ | 36 | 248,278,031 | 248,264,291 | 1 | 248,264,292 | 13,739 |
| $SU(4)$ | 28 | 18,092,279 | 18,092,273 | 0 | 18,092,273 | 6 |
| $SO(9)$ | 33 | 118,848,816 | 118,847,807 | 23 | 118,847,830 | 986 |
| $Sp(4)$ | 33 | 118,848,816 | 118,841,099 | 6,731 | 118,847,830 | 986 |

The limiting graph takes out both members of every weak recombination pair before measuring products. For example at $SU(3)$ level 36 this deletes a negative-sign stable target. A different positive-sign combination gains rank. The numerical equality of the final product rank to the original classical stable count hides both effects.

There is no assumption that the physical product preserves Taylor length or changes the dot numbers only in one direction. The bounds include zero and negative shifts and exclude extra gains with coefficients smaller than every power of the coupling. The result fixes dimensions at the two weak ends separately. No statement about a map at inverse couplings, equality of physical product tensors, or the spectrum throughout the conformal manifold follows.

## Physical inputs

1. Use the [finite radial graphs, Ward identities, separated matrix elements and weak limits](../su3_primary_20261220/WARD.md#induction-through-level-30) at the finitely many charges required in the state tests, including their indicated scalar dressings. Assume the gap off those graphs, convergence to the stated limiting frames and no additional branches. Where a first state differential is nonzero take the second graph after its pairs are removed, using convergence of the rescaled charge and metric there.
2. Use the [regular cohomological operator product and contour Ward laws](https://arxiv.org/abs/2612.11948), §§2.4, 3.3 and Appendix A of Kibe, van Leuven and Mathieson. Assume continuity of these finite matrices, with the ordinary products and free generator actions at the cusp. Identify the protected scalar generators by their power sums and use the shortening and scalar identities with these generators, including the single-scalar half-BPS ring and its polarizations. In the signed comparison we also use the free limit of the indicated quartic descent contour. The exact action on that contour's outputs at positive coupling is not prescribed.
3. To attain the gains, assume the [preprojection colour and current conditions](PHYSICAL.md#an-order-two-zero-of-the-physical-product) with the displayed coefficients valid asymptotically through first order for $SU(3),Sp(4)$ and second order for $SO(9)$. The remainder divided by the final retained power tends to zero. The upper bounds for $SU(3)$ through 35 and $SU(4)$ through 28 do not use a comparison of the two products. For $SU(3)$ through 24 the state argument needs only the local weak limits and no distant scalar charges.

For the state dimensions use the [unitary tests through 33 and 28](../su3_window_20261221/PHYSICAL.md), then the [34](../su3_window_20261221/level34/PARTNERS.md), [35](../su3_window_20261221/level35/PARTNERS.md), [36](../su3_window_20261221/level36/PARTNERS.md) and [signed tests](../so9_sp4_33_20261221/PHYSICAL.md). For clarity, the same tests work on the specified continuous weak branch. If a residual graph charge were nonzero arbitrarily close to zero, choose the least such level, divide its matrix by its norm and take a convergent subsequence. The limit is nonzero, annihilates the stabilized sources by separated insertions, and intertwines the centralizer generators at leading order. Translations from below are killed. The separated scalar test on a proposed nonzero diagonal image divides the image side by the same norm. The higher-charge rank bound persists under that division and under limits by vanishing minors. At level 36 one must use the original higher-charge graphs for this bound and the graph **after** removing the first pair at the proposed source. The cited target and translation lists exclude the resulting matrix. This step uses finite-dimensional compactness and the stated limits, without an assumption of analyticity at zero.

## How to exclude arbitrarily small additional product coefficients

Let $T$ be the free graded symmetric algebra on the individual short multiplets used in the test. Take degrees two and three for $SU(3)$, through four for $SU(4)$, and the even trace recipes for the two signed families. At any fixed level this is finite-dimensional. Higher trace identities in the unitary cases follow by polarizing and differentiating the single-scalar identities. Retaining redundant even trace recipes in the signed cases is convenient for the same reason. Let $M_g$ be evaluation on the physical cohomology at $g=g_{\rm YM}$ and $M_0$ its limit on the surviving graph. Write $K_0=\ker M_0$ and $I_0=\operatorname{im}M_0$.

On any proposed sequence of excess ranks take a subsequence on which every rank in the finite window is constant and the kernels and images converge as subspaces. Denote the limits by $K_*,I_*$. Continuity gives
$$
 K_*\subset K_0,\qquad I_0\subset I_*,\qquad
 \operatorname{ch}(K_0/K_*)=\operatorname{ch}(I_*/I_0).
$$
Here $\operatorname{ch}$ keeps the physical charges, compact representations and any charge-conjugation sign. The last equality follows by subtracting rank-nullity at each weight. A leading relation is in $K_*$ precisely when it is the limit of exact relations along the sequence. Wherever the leading map is onto, every relation lifts by subtracting the discrepancy against a fixed invertible minor. In general equality of the two kernel dimensions suffices. Multiplying an exact relation by a protected factor and applying a raising symmetry to a relation give exact relations.

The equality of characters also counts **lowest** copies, meaning the quotient by images from lower levels. Here are the details needed in using that fact.

* The Poincaré supercharges in the centralizer and holomorphic translations act by derivations. For the barred conformal supercharges use the linear-weight contour Ward law, equations (3.34) and (A.24) of the cited paper. For the unbarred $S_i^+$ the commutator with the antiholomorphic translation vanishes. The extra term from a holomorphic displacement has a factor of that displacement times the barred Poincaré charge. Its cohomological operator product is regular, so the constant term vanishes. Brackets give the remaining lowerings. Each individual short multiplet is preserved. Thus $M_g$ intertwines these actions, and the limits and the two subquotients inherit the limiting actions wherever both levels occur.
* At the limit raising and lowering are radial adjoints. On $T$ one can use the tensor-product form on the graded symmetric powers of independent short multiplets. On cohomology use the physical form. Orthogonal complements therefore split the subquotients. Starting at the lowest level, a compact lowest copy generates a fixed descendant character. Indeed the Gram matrix of raising words on it is obtained by moving the adjoint lowerings to the right with the superconformal relations. Its nullspace and all ranks depend only on the lowest representation, also for a shortened module. Removing these characters in increasing order shows equality of the lowest multiplicities. Truncation does not affect the argument through the top tested level.
* One may instead use just the two substitutions of flavours and dots, together with compact rotations. In that case the lowest copy is the compact top of a Taylor diagram. The same adjoint argument holds for this smaller algebra. This is the version used in the signed test.

For a transposed Taylor diagram $t$ with letter number $Y$ write $p,l$ for the numbers of twos and ones below row three. Its compact top has dotted degrees $(p+l,p)$, first three flavour counts $t_1,t_2,t_3$ and $2J_L=|t|-Y$, where $|t|$ counts boxes. All excess outputs here have $t_3\ge2$. A possible input at the same physical weight, gaining $v$ of each dot on going to the output, is
$$
 (t_1+v,t_2+v,t_3+v,2^{p-v},1^l)_{Y+v},
 \qquad 2-t_3\le v\le p .
$$
Indeed $R_i+J_L=t_i+p+l/2$ and $2J_R=l$ for the right highest weight. A top with third row below two has $p=0$ on its own side and cannot match. In the unitary case $(-1)^{Y+v}$ must be the output sign. In the signed cases $Y+v$ must be even. No relation between $v$ and the order in the coupling was imposed.


## Two low levels in the unitary families

In $SU(3)$ at $j=24$ the only new lowest source is $BBBBB_7$ in the notation $A=1,B=2,\ldots$ for successive row lengths. Its [three allowed adjacent tops](../su3_window_20261221/data/partners.csv) are $DDD_{10},CCCB_9,BBBBB_8$, of dimensions $0,0,0$ with the required sign. At lower levels the separated protected columns span. The normalized-matrix test already excludes a change of the state count here.

The product count requires a separate argument. At charge conjugation $-1$, flavour and right singlet, $2J_L=3$ and $(R_1,R_2,R_3)=(5/2,5/2,5/2)$, the [compact multiplicity](../su_quantum_20261221/FIRST.md) is $1+26=27$. Products account for $1+25=26$ in the leading graph. After passing to the top there are two possible input diagrams.

* $BBBBB_7$ cannot occur in $T$. An odd length requires a cubic trace. Its hook has first row three and cannot fit inside a rectangle of width two.
* At $DDD_9$ there are $9-1=8$ relations. Six are translations. Modulo them the products of relations at $(4,4,2)$ and $(4,4,1)$ by the complementary quadratic and cubic have ranks one and then two. Their lower inputs have invertible image minors at zero.

Hence the rank is **exactly 26** on this weak branch. This calculation alone uses neither a comparison of the two charge kernels beyond the leading action nor a postulated weak-coupling expansion of the product map.

For $SU(4)$ through $j=28$ the only new top is $DBBBB_9$. There are two possible inputs. The table gives the number of relations already accounted for by translating lower relations and the number still required.

| Group and input | Free | Leading product | Translated relations | Still required |
|---|---:|---:|---:|---:|
| $SU(3),DDD_9$ | 9 | 1 | 6 | 2 |
| $SU(3),BBBBB_7$ | 0 | 0 | 0 | 0 |
| $SU(4),FDD_{11}$ | 139 | 30 | 90 | 19 |
| $SU(4),DBBBB_9$ | 11 | 8 | 3 | 0 |

[cusp.py](cusp.py) computes the free multiplicities by cycles of the graded symmetric algebra. Subtract the finite stable multiplicities. In increasing Taylor degree subtract every earlier lowest relation whose extension is a vertical strip, by the [positive lowering composite](../su_windows_20261220/PROOF.md#taylor-lowering). At these fixed lengths and inside the indicated shapes no one-row primary can occur. The [complementary scalar products](../su_quantum_20261221/FIRST.md#products-of-lower-relations) supply all 19 at $FDD_{11}$. The same-length $DBBBB_9$ channel is important when the dot shift is unrestricted. Its three relations are exhausted by translation. This proves the compact rank $30+770+12=812$ of 813 and one flavour sextet outside.

## All unitary shifts through level 36 in three colours

Use the [complete signed census](../su3_window_20261221/level36/RANKS.md). Take a first level where the physical rank could exceed the tree rank. There is no change below it, so every relation at a strictly lower level has an exact lift along the sequence. For any change at 36, the same statement holds once the lower levels have been excluded. At 36 the extra relation in $K_0$ from the first hit at $EEEB_{11}$ has negative sign and $2J_L=6$. No lowest excess output has its compact quantum numbers. This new kernel vector requires no lower-level assumption.

The [full translation subtraction](../su_quantum_20261221/RELATIONS.md#selection) gives 26 distinct lowest outputs. The unrestricted test finds 39 distinct input positions besides the empty $BBBBB_7$. Only 14 had to be treated when positive shifts alone were allowed. For instance the undotted level-30 class $GDD_{10}$ has a possible **negative** shift from $FCCB_9$. The [replay](cusp_replay.py) builds the entire downward closure of 1,165 positions with 9,427 operation maps, 9,383 nonempty. It uses the [last-operation relations and rational rank argument](../su_quantum_20261221/RELATIONS.md#last-operations). Their role here is entirely classical. Modulo exact lifts from below one may keep the last translation or scalar multiplication formal and replace its parent by its finite stable class. Identities of the free input algebra are then zero identically. At the minimum physical level of the output, every last operation acts on parents of strictly smaller physical level.

| Input | Last columns | Independent identities | Leading image | Unaccounted |
|---|---:|---:|---:|---:|
| $FCCB_9$ | 221 | 140 | 81 | 0 |
| $DCCBB_9$ | 143 | 94 | 49 | 0 |
| $GCCB_{10}$ | 391 | 268 | 123 | 0 |
| $FCCBA_{10}$ | 895 | 667 | 228 | 0 |
| $EDCBAA_{10}$ | 2,804 | 2,055 | 749 | 0 |
| $CCCBBB_{10}$ | 49 | 42 | 6 | 1 |

Every other tested remainder is zero. The one allowed loss of an input is a singlet at the endpoint. The [first product coefficient](PHYSICAL.md#why-only-the-current-enters) realizes it at $BBBBBBB_9$. There are no descendants of this singlet inside the window. Thus the upper and lower bounds coincide at every physical charge.

### The scalar test on the physical singlet

Take a continuous class approaching the [level-24 singlet $X_7$](CARTAN.md), with its nonzero component modulo products. Let $p=\operatorname{Tr}(x_1^2)/2,\ q=\operatorname{Tr}(x_1^3)/3$ be the two scalar power sums, with the physical product understood. At the charges of $q X_7$ the quotient is zero. At the charges of $p X_7$ the sole outside class at the limit has a nonzero composite of four reverse shears to level 24. The quotient dimensions just proved are constant, so this composite on the quotient stays injective for sufficiently small $g_{\rm YM}$. Each individual reverse shear kills $p$ and sends $X_7$ to a level with zero quotient. By the contour derivation law, $p X_7$ is a product of protected factors as well. Both dressed classes are nonzero by their tree diagonal polynomials and continuity. In particular
$$
 \operatorname{Ann}_{\mathbb C[p,q]}(X_7+\operatorname{im}M_g)=(p,q)
$$
on this weak branch. The product image is closed under multiplication by $p,q$, so this ideal statement requires no assumptions on the dimensions at still higher charges.


## The signed families without a dot filtration

For $SO(9)$ use $K_0,I_0$ as above. For $Sp(4)$ first remove the known simple gains. More precisely the first coefficient on $K_0$, modulo $I_0$, is the [formal first remainder times its fixed current coefficient](PHYSICAL.md#why-only-the-current-enters). Write $K_1$ for its kernel in $K_0$, and $I_1$ for the inverse image of its image under projection modulo $I_0$. Then
$$
 K_*\subset K_1,\qquad I_1\subset I_*,\qquad
 \operatorname{ch}(K_1/K_*)=\operatorname{ch}(I_*/I_1).
$$
For the first inclusion project an exact relation to the cokernel of $M_0$, divide by $g_{\rm YM}$ and take the limit. For the second, apply the product to a fixed tree relation, divide and take the limit. Both spaces are invariant under the limiting centralizer actions by differentiating the intertwining identity on the tree kernel modulo the tree image. This removes exactly 6,731 symplectic components. No order of a possible subsequent gain is assumed.

Use the substitution version of the character argument. The complete lists of available **output** tops are, with multiplicities in parentheses,
$$
\begin{array}{ll}
 SO(9): & FCCB_{12}, FCCBA_{12}, FDCB_{12}, GCCAA_{12}, GCCB_{12},
                DCCBB_{12}\ (2), CCCBBA_{12},\\
 Sp(4): & EBBBB_{11}, EBBBBA_{11}, ECBBB_{11}, GCCAA_{12}, FBBBB_{11},
                CBBBBB_{11}.
\end{array}
$$
These follow from the [leading table](../so9_sp4_33_20261221/data/comparison.csv) and [simple gains](../so9_sp4_marked_20261221/data/gains.csv). Matching to every even input with the same physical labels gives the following nine tests. A dash means that the input is unnecessary in that family.

| Input | Free | $SO(9)$ in $K_0$ | $Sp(4)$ in $K_1$ | Lower relations by products and translations | Including the contour |
|---|---:|---:|---:|---:|---:|
| $FCCB_{12}$ | 77 | 12 | 12 | 12 | 12 |
| $GCCAA_{12}$ | 415 | 18 | 18 | 18 | 18 |
| $DCCBB_{12}$ | 15 | 7 | 7 | 7 | 7 |
| $GCCB_{12}$ | 294 | 19 | 19 | 19 | 19 |
| $FDCB_{12}$ | 385 | 24 | 24 | 24 | 24 |
| $FCCBA_{12}$ | 336 | 26 | 26 | 26 | 26 |
| $CCCBBA_{12}$ | 3 | 2 | — | 2 | 2 |
| $FEE_{14}$ | 66 | 30 | 29 | 28 | 29 |
| $EEEA_{14}$ | 44 | 18 | — | 17 | 17 |

The [two-prime calculation](cusp_replay.py) uses the [seven- and four-plane frames](../so9_sp4_marked_20261221/CURRENT.md#seven-and-four-planes). It forces generation at **all nine endpoints**, even where the former positive-shift test was empty. A lower kernel is taken directly from the four-plane calculation only when its dimension equals the diagonal kernel and there is no possible first gain on it. In this case containment and the dimensions identify the full required space. Otherwise the computation uses only previously generated columns. All tests of actual products and translations in the last two columns act on limits of exact relations from smaller levels. These lifts are available by induction in the physical level. In fact every last translation or multiplication costs at least two levels. The nine tests have minimum levels 30, 32 or 33, so their parents cost at most 31. Through 31 the sole new test is $FCCB_{12}$ at 30, fully exhausted by its lower parents. A substitution of cost one between levels 32 and 33 is already included by matching lowest characters.

### The 29th relation

We detail why the [quartic operation](../so9_sp4_marked_20261221/CURRENT.md#tree-action) can be used on a limit of physical relations. The only required output is undotted $FEE_{14}$ at level 32. Use the constant-weight descent contour of the twice translated $\operatorname{Tr}(x_k^4)/4$, with translations in the two flavours other than $k$. It raises the level by six. Its derivation law is the separated contour identity (3.34) in [Kibe, van Leuven and Mathieson](https://arxiv.org/abs/2612.11948).

At the free end a single transformed letter contracts. Untransformed BPS letters have no separated contractions. At zero dots the pairings are between a scalar and the complementary two-flavour fermion, in either order, as in (3.51)–(3.52) there. Their relative action is fixed by the quadratic contour, the supercharge appending $k$, as in (A.21)–(A.24). In the odd generating series $C$ the quadratic variation is $\partial_{\theta_k} C$ and the quartic one replaces this by $(\partial_{\theta_k} C)^3$. Indeed the four cyclic choices cancel the $1/4$ and the cube already lies in the adjoint for either form transpose. On diagonal planes, calling the one-, two- and three-flavour coefficients $X_i,B_{ij},C_{ijk}$, this gives, up to the same nonzero contour factor,
$$
 \delta X_i=3 X_k^2 B_{ik},\qquad
 \delta B_{ij}=3 X_k^2 C_{ijk}-6 X_k B_{ik} B_{jk}.
$$
The second term comes from the two orders of the odd factors. These are precisely the two entries tested in the seven-plane frame.

There is a possible regularity issue in applying a physical contour to a relation. Its action on a single factor must have a bounded expansion in products with the prescribed leading expression. Here this follows from a small charge bound. The parents have $j=26$, $Y=12$, $2J_L=1$ at zero dots and fit inside $FEE$. Each of their leading trace hooks therefore has length at most six. Lift the relation continuously at level 26 using trace generators of degrees at most eight for the correction. This is possible by the scalar identities and the full leading rank there. Keep the same physical spin. In every recipe the sum of the Taylor excesses of the factors is one. A factor from a trace of degree $m$ with excess $h$ has hook $(m,1^h)$. It has at most $2+h$ dots, since each odd label occurs at most once in the first row of the transposed model. Hence
$$
 j_{\rm factor}\le 2(m+h)+2+h\le21,\qquad
 j_{\rm after\ contour}\le27 .
$$
Up to level 27 the tree product already spans the entire surviving space in **both** groups. For any prescribed free contour expression on a factor, correct the vanishing discrepancy by an invertible tree minor there. The correction tends to zero. For leading undotted factors the required free expression exists already in universal cohomology by the free contraction and stable calculation. Thus the contour of the continuous relation, expanded by the derivation law, gives an exact relation with the computed limit. There is no division by a vanishing product. The independent dimension increases from 28 to 29.

The table leaves no symplectic gain beyond $I_1$. Orthogonally it leaves at most one lowest copy each at $FEE_{14}$ and $EEEA_{14}$. The [two order-two tests](PHYSICAL.md#why-only-the-current-enters) realize them, including their substitution images. The truncated characters give $3+18$ and $2$ components respectively. This proves the claimed bounds and their distribution at all charges. In particular a further gain confined to coupling orders invisible to a power expansion cannot fit in the missing kernel. The [finite gauging](GAUGING.md) projects these physical dimensions under the same inputs and the inherited choice of the protected algebra.

## Replay

Run `python3 -B cusp.py` for the sign and shift enumeration and the independent small character checks. Run `python3 -Bu cusp_replay.py` for the signed and unitary minors. The calculation uses NumPy, python-flint, a C++20 compiler, and Accelerate or OpenBLAS. The two sections may be run separately with the arguments `signed` and `unitary`. The computation checks linear algebra on the limiting spaces. The physical inputs are hypotheses in the argument above.
