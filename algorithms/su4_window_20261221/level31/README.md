# A fourth $SU(4)$ generator at level 31

[Through 30](../level30/README.md) · [Rank proof](RANKS.md) · [Signed blocks](data/su4-31.csv.gz) · [Physical charges](data/physical-su4.csv.gz) · [Verification](receipt.txt)

Use the relative Taylor complex of undeformed $\mathcal N=4$ SYM and level $j=2(E+J_L)$ for energy $E$ and left spin component $J_L$. Letters $A=1,B=2,\ldots$ specify successive row lengths in the transposed Taylor diagram. The subscript counts letters in the operator.

**$DBBBBA_{10}$ gives one new lowest copy.** At charge conjugation $+1$ the two adjacent split ranks leave
$$
20\,003-13\,386-6\,608=9.
$$
Products have rank eight. The [cycle and dual](data/witness-251.txt) pair to one, also in the [second field](data/witness-239.txt). At the first level its flavour rows are $(4,2,2)$. The two dotted degrees are $(3,2)$ and $(2,3)$. Hence the copy contributes $2(3\cdot1\cdot4/2)=12$ components.

The same diagram at length nine has 31 classes of charge conjugation $-1$. Thirty are stable. The remaining class is a translation of $DBBBB_9$. Across both lengths there are 24 components outside the stable image on the new diagram, of which twelve belong to the new generator.

| Outside the stable image | At 31 | Through 31 |
|---|---:|---:|
| $DBBBB_9$ | 120 | 252 |
| $DCBBB_9$ | 48 | 56 |
| $EBBBB_9$ | 60 | 70 |
| $BBBBBB_9$ | 6 | 7 |
| $EBBBB_{10}$ | 60 | 70 |
| $DBBBBA_9$ | 12 | 12 |
| $DBBBBA_{10}$ | 12 | 12 |
| **Total** | **318** | **479** |

## Quantum product test

In the [ordered theory](../../n4_d2_20261219/WARD.md) stable classes have closed lifts. For any first nonzero differential of order $r>0$, the third Taylor row of its source has length at least $r+2$. Every excess type above has third row two. This excludes state differentials to every order, retaining the freedom to add lower homogeneous corrections.

Under the [marked specialization hypotheses](../../su_quantum_20261221/SATURATION.md) a new leading product direction at $DBBBBA_{10}$ could only come from the two-loop division of a relation at $FDDA_{12}$. Its commuting image has dimension 98. The finite rank is **99**. Using the commuting image alone would leave $860-761-98=1$ apparent relation. The [finite calculation](RANKS.md#the-last-relation) gives
$$
860-761-99=0.
$$
Thus all four generators stay outside the marked Laurent image through level 31. This tests the division of trace products separately from the lifting of states.

## Complete counts

The [ledger](data/su4-31-summary.json) includes the unit and all allowed dotted derivatives. Each earlier signed native row agrees with the [previous calculation](../level30/data/su4-30.csv.gz).

| Count | At 31 | Through 31 |
|---|---:|---:|
| Native charges | 1,050 | 8,414 |
| Signed length blocks | 30,408 | 202,678 |
| Nonzero cohomology blocks | 7,452 | 49,453 |
| Finite cochains | 8,527,315,488 | 16,056,961,609 |
| Classical and ordered surviving dimensions | 35,247,204 | 87,038,125 |
| Stable image | 35,246,886 | 87,037,646 |
| Proper products | 35,246,268 | 87,029,373 |
| Quotient by proper products and dotted translations | 306 | 700 |

The [partner check](data/partners.csv) also includes zero and negative shifts. The new nonempty possible targets are $ECCBA_{11}$ and $ECCBA_{12}$. Their ranks 99 and 6 agree with diagonal restriction. The [separated-insertion argument](../../su3_window_20261221/PHYSICAL.md#two-separated-insertions) excludes images in these spaces under the stated current, weak-cusp and Ward hypotheses. There are 41,262 nonempty magnetic spaces and 5,098 compact highest spaces, with 24,978 and 3,208 adjacent matrices respectively. The [charge-one continuation](../../instanton_current_20261220/INSERTION.md#physical-inputs-and-chirality) requires its additional physical assumptions. Finite coupling remains open.

## Reproduce

Use Python 3.10 or later, NumPy, python-flint, C++20, patch and Accelerate or OpenBLAS with assertions enabled.

~~~sh
python3 -Bu verify.py
python3 -Bu reproduce.py smoke
python3 -Bu reproduce.py generators
python3 -Bu reproduce.py products
python3 -Bu reproduce.py parents
python3 -Bu reproduce.py columns
python3 -Bu reproduce.py signed
~~~

The first five commands audit the two signed tables, recompute the new generator diagram, test the cycles and duals, reconstruct all product relations and check the closed parents. The last two commands perform the expensive full finite product test and all 42 new signed split calculations in both fields.
