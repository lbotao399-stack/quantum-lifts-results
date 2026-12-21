# Exact classical ranks and the product quotient

[Tables and commands](README.md) · [First differential](ARROW.md)

Use the [relative divided letters](../frontier_20261220/G2.md). At a transposed Taylor diagram $t$ of size $d$, let $C_Y$ be its multiplicity space of $Y$ letters and $D_Y=Q_0$ its split to $Y+1$. Write $H^Y$ for the resulting cohomology. Use the [Chevalley paths and dual Taylor frames](../g2_d2_20261219/FRAMES.md), with the same unit-pivot argument at 251 and 239. Each incident rank is bounded below by its pivot count. The independent root-denominator computation in [the audit](../frontier_20261220/native_counts.py) counts 1,820,070,406 cochains across 86,135 native blocks.

## Length induction

Subtracting the two rank bounds from $\dim C_Y$ gives an upper bound for $\dim H^Y$. A zero makes both adjacent ranks exact. Every equality in the argument below does the same. Consequently the annihilators of an exact incoming image lift over the local ring at the prime, by solving on the unit minor. For the same reason modular cycles lift once the outgoing rank is exact. Use the [filtered elimination checks](../frontier_20261220/G2.md#exactness-over-the-rationals) and induct first on degree and then on length.

* At nine the two [known degree-eleven classes](../frontier_20261220/G2.md) lie at $EBBB$ and $DCBB$. All lowerings vanish by degree. By [Taylor lowering](../su_windows_20261220/PROOF.md#taylor-lowering) each starting copy contributes one copy per vertical strip. The injection holds on their direct sum since the lowering composite is positive on each summand. At each of the 424 diagrams the number of such strips equals the upper bound, including zeros. This gives 23 copies. All smaller odd lengths vanish, excluding every proper factorization at nine.
* At ten the generated columns reach the upper bound except in the four source rows below. Each uses only previously lifted classes. In those four rows both adjacent cohomologies vanish, giving equality directly. The [nonzero first maps](ARROW.md) give the missing upper bounds on generation in the first three rows, and the calculation below gives the fourth. The argument for the first maps needs only the **lower** bounds on generation.
* At eleven the ten copies are products of length-nine classes with a quadratic row or translates of those products. At every subsequent length the generated columns attain the upper bound. [The route check](pages.py) verifies at each positive step that the preceding rank is already exact and that the selected columns use the indicated earlier spaces.

| $t$ at $Y=10$ | $\dim C_{10}$ | $\operatorname{rank}D_9$ | $\operatorname{rank}D_{10}$ | $\dim H^{10}$ | Generated |
|---|---:|---:|---:|---:|---:|
| $ECCAA$ | 14,424 | 8,747 | 5,663 | 14 | 13 |
| $FCCAA$ | 42,914 | 20,769 | 22,077 | 68 | 67 |
| $EDCAA$ | 67,687 | 34,328 | 33,288 | 71 | 70 |
| $EBBBB$ | 5,790 | 3,656 | 2,128 | 6 | 5 |
| $DBBBAA$ | 2,277 | 1,772 | 504 | 1 | 1 |
| $EBBBAA$ | 12,703 | 8,312 | 4,384 | 7 | 7 |
| $DCBBAA$ | 23,605 | 15,763 | 7,833 | 9 | 9 |

## The product bound at $EBBBB$

The first row has length five, so no factor containing the sextic row is possible. By the translation Leibniz rule all quadratic products factor through a last translation or multiplication by the scalar quadratic. The full earlier cohomologies in these routes are generated. [maps.cpp](maps.cpp) pairs the maps with functionals zero on the entire incoming image and evaluates to the identity on the saved cohomology basis.

| Last operation | Parent | Domain dimension |
|---|---|---:|
| Translation | $EBBBA_{10}$ | 1 |
| Quadratic | $EBBB_8$ | 7 |
| Quadratic | $DBBBA_8$ | 9 |
| Quadratic | $CBBBB_8$ | 3 |

Leave the last map formal on these 20 inputs. As in the [earlier relation test](../frontier_20261220/relations.py), put the new slots in the same order by adjacent Taylor exchanges. Two quadratic multiplications commute. The commutator of a translation with multiplication by a quadratic is multiplication by the translated quadratic. It vanishes on symmetrizing all three added slots, since the translated row is a hook. It commutes with another quadratic multiplication. On all admissible earlier classes these three identities give the following columns.

| Identity | Columns added | Cumulative rank |
|---|---:|---:|
| Two quadratic multiplications | 78 | 11 |
| Symmetrized translation commutator | 9 | 14 |
| Commutator with the other quadratic | 112 | 15 |

These are rational identities. All earlier maps have rational lifts in the selected bases because their incident ranks are exact. Thus the tested relation minor gives rank at least 15 over the rationals. The product minor has rank at least five. Together
$$
5\le\dim(\text{generated})\le20-15=5.
$$

## Proper products

There is no length-one factor. At length ten every proper factor therefore lies in the generated algebra. Every generated class at ten is proper by degree in the basic generators. At eleven all classes are proper. At other lengths apply [the invariant-polynomial and hook calculation](../frontier_20261220/BASELINE.md#exceptional-reference). Subtract the unit and one primitive on each of the translated quadratic and sextic hooks, including the scalar rows themselves. Apply the [dotted intersection formula](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) to the quotient. The native totals are
$$
6\,487\,600-6\,472\,306-2\,844\,197+2\,835\,120=6\,217 .
$$
