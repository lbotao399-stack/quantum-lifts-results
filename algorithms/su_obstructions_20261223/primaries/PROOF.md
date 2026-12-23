# Separating generators from products and translations

[Result](README.md) · [Boundary and Cartan checks](verify.py) · [Product identities](relations.py) · [Cycles and functionals](witness.cpp)

## The adjacent ranks

Use the [signed splitting matrices](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) of the classical supercharge $Q_0$. In transposed Taylor notation $A=1,B=2,\ldots$ write $Y$ for the letter count and $C$ for charge conjugation. The compact tops have no dotted degree. An incoming or outgoing minor is first used only as a rational lower bound on the corresponding rank. The path construction is unchanged, with three colours and total Taylor degree at most 21. The primes 251 and 239 are larger than three times that degree. The character calculation includes every finite-colour identity. The table generator restricts the *list* of diagrams to the required diagrams and all subdiagrams, retaining all paths for each of them.

| Type | $Y$ | $C$ | Cochains | Incoming | Outgoing | Difference |
|---|---:|---:|---:|---:|---:|---:|
| GFF | 12 | $+$ | 22,645 | 8,705 | 13,938 | 2 |
| GGF | 12 | $+$ | 28,033 | 9,187 | 18,844 | 2 |
| GGG | 12 | $+$ | 14,502 | 4,125 | 10,374 | 3 |
| GGE | 10 | $+$ | 4,655 | 743 | 3,912 | 0 |
| GGG | 11 | $-$ | 5,216 | 1,096 | 4,119 | 1 |

At every positive difference the two neighbouring differences in the same sign are zero. Increasing either incident rank would give a negative dimension at that neighbour. The ranks are therefore exact over the rationals. The [second prime](verify.py) checks the full profiles used here.

## Upper bound of one at GFF

Every positive factor of a proper product with these three-row outputs also has at most three rows. By [the earlier census](../../su3_window_20261221/level36/README.md), every class of positive level below 24 is stable. Since $2\cdot24>42$, at least one factor is stable. Connected stable classes are the [translated scalar traces](../../su_windows_20261220/PROOF.md#rational-ranks-and-stable-columns). Reduce to degrees two and three by the traceless Cayley–Hamilton identity and polarize. For a product involving a translated factor move a translation to the whole product by Leibniz, plus a term in which it acts on the other factor. Iteration leaves a translation on a class of the same length, or multiplication by an undifferentiated scalar of degree two or three. Signs and the horizontal strip rule give the following exhaustive last operations into GFF.

| Operation | Parents | Length | Sign | Available copies |
|---|---|---:|---:|---:|
| Translation | FFF, GFE | 12 | $+$ | $0+1$ |
| Quadratic | FFE, GFD | 10 | $+$ | $2+8$ |
| Cubic | FFD, GFC | 9 | $-$ | $2+2$ |

All the indicated parent spaces are stable. Conversely every stable expression at length twelve is proper since all connected traces above length three reduce to products. Thus the sum of proper products and translates equals the stable space. There are fifteen trial columns.

We give a rational upper bound on these columns. In the [last-operation calculation](../../su3_window_20261221/level35/relations.py), leave the final operation formal. Multipliers commute, translations anticommute, and the full symmetrization of the commutator of translation with a scalar multiplier vanishes by the hook identity. An iterated commutator with one, two or three translations is multiplication by the corresponding derivative and commutes with another even scalar multiplier. Apply these relations to every admitted earlier column, reordering the added slots by adjacent Taylor exchanges. Each resulting vector lies in the kernel of the last-operation map over the rationals.

For the 244 spaces needed recursively one must account for **six** earlier spaces where the Cartan restriction misses a stable direction. At faithful spaces use the actual independent diagonal basis and operation matrices. At a deficient space take the direct sum of the preceding spaces for each permitted final operation. Compute the above relations and keep a basis of the quotient. The ranks are

| Type | $Y$ | Last columns | Relations | Remaining | Cartan |
|---|---:|---:|---:|---:|---:|
| DDD | 9 | 5 | 4 | 1 | 0 |
| EDD | 9 | 13 | 12 | 1 | 0 |
| EED | 9 | 9 | 7 | 2 | 1 |
| EEE | 10 | 5 | 4 | 1 | 0 |
| FEE | 10 | 12 | 10 | 2 | 1 |
| FFE | 10 | 7 | 5 | 2 | 1 |
| GFF | 12 | 15 | 14 | 1 | 0 |

The first six remainders are the previously proved stable dimensions. At each step the relation minor is a unit at 251. Quotient coordinates obtained using it thus lift recursively to rational coordinates with denominators prime to 251. Project the retained columns to the Cartan when the next space is faithful. This justifies the use of the matrices at the next step without discarding a hidden relation or a hidden vector. In the last row fourteen independent rational relations give the bound one.

## Rational witnesses

Independently restore [46 earlier signed parent spaces](../../su3_window_20261221/level36/parent_columns.py) from the saved choices. Multiply the two columns of FFD and then the two of GFC by the cubic scalar. Project to GFF. On the two dual rows of the initial split basis, the evaluations reduce to
$$
\begin{pmatrix}
0&23&0&-88\\
0&24&0&-70
\end{pmatrix}
\pmod {251}.
$$
The second column is nonzero. The rational rank is exactly one by the preceding bound. Keep this column and append the first original quotient column. The duals in this basis evaluate on the four products to
$$
\begin{pmatrix}
0&1&0&18\\
0&0&0&0
\end{pmatrix}
\pmod {251}.
$$

Here is the construction of the duals and of the rational lifts. At each of GFF, GGF and GGG omit the input coordinates at the independent pivot rows of the full incoming split. This takes a linear complement to the image. On the complement solve the outgoing kernel by full packet elimination. For each free coordinate set it to one and the others to zero. Extend evaluation on these free coordinates to functionals killing the incoming columns by solving on their pivot rows in reverse order. [The code](witness.cpp) checks both the original outgoing equations and the transposes of all incoming equations. It tests the identity pairing on the initial basis and after each change of basis. At a new class the additional column is the first initial kernel column, hence has zero incoming pivot coordinates. All operations use unit minors. Lifting the free entries and solving the same pivot equations over the rationals satisfies every omitted equation by equality of the ranks. The determinant on the changed basis remains nonzero. Applying its inverse on the dual side gives the rational separating functionals.

## The two translations

The full Cartan tensor space of GFF at twelve is zero. Its two one-box predecessors have either zero cohomology at twelve (FFF) or injective restriction (GFE, dimension one). Restriction commutes with the [Taylor lowerings](../../su_windows_20261220/PROOF.md#taylor-lowering), so both columns at GFF are killed by every lowering. Append a flavour to row two and then row three, that is, take the vertical strip from GFF to GGG through GGF. The lowering identity proves injectivity on both copies and also on the quotient by proper products. The independent evaluation on the two initial dual bases at the destinations gives
$$
\begin{pmatrix}-50&-16\\76&-74\end{pmatrix},\qquad
\begin{pmatrix}55&-99\\93&83\\33&-94\end{pmatrix}
\pmod{251}.
$$
The first determinant and the upper minor of the second matrix are $4916$ and $13772$, respectively. Both are units. At GGF this exhausts the two-dimensional space. One line is stable and proper, while the other remains outside proper products.

At GGG a one-box removal gives only GGF. Horizontal strips of sizes two and three leave only GGE and GGD. The two possible parent dimensions are zero by the signed GGE row above and the [GGD table](../../su3_window_20261221/level36/data/su3-36.json.gz) at length nine. Thus the whole sum of proper products and translations is precisely the two-dimensional translated image. One of its columns remains nonproper by lowering. This leaves one stable and proper column, one nonproper translation and $3-2=1$ new class. The third dual row on the two translations is $(0,0)$ and on the new class is one. The top flavour dimensions follow from the row differences $(1,0),(0,1),(0,0)$, giving $3,3,1$.

## The negative sign

At length eleven the nonproper line of FFF has [a nonzero first differential](../../su3_d1_20261221/README.md) into EEEB. Use the [ordered translation and lowering identities](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels). All dotted lowerings vanish on the undotted source. The only flavour predecessor is FFE and its length-eleven space is stable, so every lowered source is killed by the first differential. Consequently its nonzero image is killed by every lowering. Apply the three distinct flavour translations to this image. To check nonvanishing on this weight directly, let $T_i$ append flavour $i$ and $L_i$ lower that flavour. The image $v$ has degree 17, five of each flavour and is a flavour determinant power. Off-diagonal flavour replacements on it vanish. Using the lowering anticommutator in succession gives
$$
L_3L_2L_1T_1T_2T_3v
=(19-5)(18-5)(17-5)v=2184v.
$$
The three distinct translations of the source give the flavour determinant strip to GGG. Its only allowed first target is FFFB by the [Taylor shift](../../su3_window_20261221/level36/PARTNERS.md). Commuting the first differential through the three translations gives that translated image up to sign. Therefore the single negative copy at GGG maps with rank one to FFFB. Its source is a translate, independent of the two positive-sign lowest classes at length twelve.
