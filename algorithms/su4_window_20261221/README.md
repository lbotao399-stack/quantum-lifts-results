# $SU(4)$ through level 29

[Earlier levels](../su_windows_20261220/README.md) · [Next test](TEST.md) · [Signed ranks](comparison.txt) · [Independent checks](inspect.txt) · [Native blocks](data/su4-29.csv.gz) · [Taylor types](data/su4-29.json.gz) · [All physical neighbours](data/physical-su4.csv.gz)

Use the divided relative complex of [the signed calculation through 28](../su_windows_20261220/PROOF.md). For energy $E$ and left spin $J_L$ the level is $j=2(E+J_L)$. The [ledger](data/su4-29-summary.json) includes the unit. All 30,681,131 classical dimensions survive the ordered differential. Exactly 42 lie outside the marked Laurent image.

| Count | At 29 | Through 29 |
|---|---:|---:|
| Native charges | 840 | 6,383 |
| Signed blocks | 22,848 | 144,530 |
| Nonempty cohomology blocks | 5,664 | 35,348 |
| Finite cochains | 1,880,392,692 | 3,517,965,155 |
| Classical cohomology | 12,588,852 | 30,681,131 |
| Stable image | 12,588,816 | 30,681,089 |
| Proper products | 12,588,204 | 30,674,042 |
| Quotient by products and dotted translations | 36 | 275 |

## Rational dimensions

At transposed Taylor diagram $t$ of degree $d$ with letter number $Y$ write $C$ for charge conjugation by minus transpose. Take $t_4\le2$ and $2d$ plus the number of boxes below row three at most 29. This adds 33 diagrams to the original 325. The colour calculation uses the [finite Chevalley and permutation frames](../g2_d2_20261219/FRAMES.md) with both signs. The [adaptation](level.patch) fixes the middle simple root of $A_3$ and interchanges the other two. The fixed adjoint highest vector has positive sign for the pinned diagram automorphism. Indeed the triple bracket of the three raising operators in chain order is unchanged on reversal by antisymmetry and Jacobi. This automorphism differs from minus transpose by inner conjugation, hence agrees on invariant tensors.

The signed cochain dimensions follow from [the two permutation traces](../su_windows_20261220/PROOF.md#complete-character-and-finite-relations). Independently [four.py](four.py) uses the ordinary and folded Weyl denominators on each cycle. In the two outer eigenvalue coordinates the zero-weight trace on a cycle of length $k$ is $1$ for odd $k$ and $3$ for even $k$. The Cartan eigenvalues under folding are $1,1,-1$. The four fixed roots give $(\pm 2k,0),(0,\pm 2k)$. The remaining eight roots are interchanged in pairs and contribute only for even $k$, twice each $(\pm k,\pm k)$ with independent signs. The expanded counts agree at every native block.

For each sign the two incident split ranks at 251 give an upper bound on cohomology. The [239 calculation](data/su4-29-239.json) agrees. All bounds with $C\ne(-1)^Y$ are zero. Thus only one parity of $Y$ remains in each sign. Euler characteristic already forces equality in every other bound. This is checked for all $2\cdot358=716$ sectors. The incident ranks are therefore rationally exact. In total
$$
3\,517\,965\,155-2\cdot1\,743\,642\,012=30\,681\,131 .
$$

Products of the quadratic, cubic and quartic rows and Taylor translations attain every new bound. Their independent minors lift over the local rings because the incoming ranks and parent cycle spaces are fixed. The [terminal scalar calculation](../su_windows_20261220/PROOF.md#terminal-scalar-quotient) applies with $4d\le56$. The only earlier excess copy is [the negative class](../su_windows_20261220/FOUR.md) in type $(4,2,2,2,2)$ at length nine. Its first level is 28 and any positive factor has level at least four. For the proper rank subtract the unit and each basic connected hook from the stable image. The [translation intersection](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) then gives
$$
30\,681\,131-30\,674\,042-11\,205\,111+11\,198\,297=275 .
$$

## The extra 36 components

For dotted degrees $n_+,n_-$ and flavour counts $\theta_i$ use $2J_R=n_+-n_-$, $2J_L=d-Y$ and $2(R_i+J_L)=2\theta_i+n_++n_-$, with right spin $J_R$ and internal charges $R_i$. The only excess type has $d=12$, $Y=9$, $2J_L=3$, $C=-1$. At level 28 its flavour rows are $(4,2,2)$ with both dotted counts two. At 29 a further box must go into a dotted vertical strip. It can be removed from the first or third flavour row. The surviving horizontal diagrams are $(3,2,2)$ and $(4,2,1)$, each with dotted doublet. Thus
$$
\begin{aligned}
j=28&:\quad\frac{3\cdot1\cdot4}{2}=6,\\
j=29&:\quad 2\left(\frac{2\cdot1\cdot3}{2}+\frac{3\cdot2\cdot5}{2}\right)=36 .
\end{aligned}
$$
These are components of the same Taylor type. They have no positive ordered state shift since the third row has size two. All stable sources have closed lifts. For products the [only possible first new input](../su_quantum_20261221/FIRST.md) at the lowest weight is the second division from $(6,4,4)$ at length eleven. Its 19 required relations lift. The [two shear operations](../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction) exclude a new leading direction on the higher components. The full Laurent quotient through 29 therefore has dimension $6+36=42$.

## Physical partners

Assume the [current and separated Ward identities](../su3_window_20261221/PHYSICAL.md). A first action on the new components intertwines the forward substitutions from the lower level. At the bottom the [three shifts](data/partners.csv) $-2,-1,0$ have multiplicities $0,10,0$ in the required sign. All ten directions are detected by the [diagonal test](../su3_window_20261221/data/four-columns.txt). The [separated insertions](../su3_window_20261221/PHYSICAL.md#two-separated-insertions) exclude an image there. Under these hypotheses all 17,621 magnetic and 2,300 compact adjacent matrices vanish. The [charge reconstruction](charges.py) checks the inverse decomposition of 30,226 magnetic spaces into 3,784 compact multiplicity spaces. All rows through 28 agree with the earlier calculation. Application to instanton coefficients requires the [additional microscopic and expansion hypotheses](../instanton_current_20261220/INSERTION.md#physical-inputs-and-chirality). No assertion at finite inverse coupling follows.

## Replay

Use Python 3.11 or later, NumPy, python-flint, C++17, patch and Accelerate or OpenBLAS. Run here with assertions enabled. The last command regenerates the two full colour calculations and compares the recorded files without overwriting them.

~~~sh
python3 -B -u run.py --audit
python3 -B -u charges.py
python3 -B -u run.py
~~~
