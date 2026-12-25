# Rational ranks at nine colours

[Scope and counts](README.md) · [Endpoint resolution](../so11_window_20261220/RESOLUTION.md) · [Operations](../so11_window_20261220/OPERATIONS.md) · [New restriction calculation](RESTRICTION.md)

## Resolution and upper bounds

Use the transposed Taylor diagram $t$ of degree $d$. The three flavour strips are horizontal and the two dotted strips vertical. The conditions $t_4\le2$ and $2d+|t_{>3}|\le36$ are necessary and sufficient by filling the first three rows with the three flavours and the remaining columns with dots. We use all 755 diagrams with $d\le16$. The set is closed under taking subdiagrams.

In the [endpoint resolution](../so11_window_20261220/RESOLUTION.md#all-endpoint-relations) the largest permitted Gram minor is now nine. After the endpoint sign twist the identity dual has paired rows and first row at least ten. Take $n=10$ instead of twelve in the complex $F_n$ of opened edges. The dominance bound there becomes $Y-n\le6<10$ at letter number $Y\le16$. For the independent Weyl count start at $(7,5,3,1)$ and use all 32 roots of $B_4$ and the zero weight four times. The 19,246,257 identity cochains in 565 nonempty diagrams give 2,593,049 coordinates after the adjacent joins. These are diagram multiplicities, before native weights.

Here $p$ counts odd path ends and $q$ is the total excess of slots over letters in the positive closed hooks. The original length in the dual identity complex is $Y=d-p-q$. The cut differential preserving $q$ acts on open paths and closed scalar words. A corrected closed hook $(k,1^q)$ alone has cut dropping $q$ and adding $q+1$ odd ends. Use the [unit-minor elimination](../so11_window_20261220/RANKS.md#the-bound-and-its-nine-cancellations) over the rationals localized at 251. The permutation orders through 32 slots, spin contractions, idempotents and homotopies in that proof have unit denominators. The two endpoint sections at 251 and 239 and the auxiliary spin count must have the same rational character dimensions. The [driver](run.py) makes these checks before using the ranks. The second field changes the order of the paths and computes the quotient by the scalar shift directly.

[The diagram checks](pages.py) give 5,719 open and scalar coordinates in 494 diagrams after eliminating the preserving unit pairs. Tensoring with positive hooks gives 14,127. The first drop removes the following numbers of pairs from $(p-2,1)$ to $(p,0)$. This table concerns the filtration of the **classical identity complex**, independently of the loop expansion.

| $d$ | $p=2$ | $p=3$ | $p=4$ |
|---:|---:|---:|---:|
| 14 | 1 | 0 | 0 |
| 15 | 0 | 3 | 0 |
| 16 | 38 | 3 | 5 |

This gives $14127-2(1+3+38+3+5)=14027$ as an upper bound. The file [so9.json.gz](data/so9.json.gz) gives each remaining count under `graded` in order $(p,q,\text{multiplicity})$. Here are the sums at each original length.

| $d$ | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 5 | | | | | | |
| 11 | 13 | 2 | | | | | |
| 12 | 19 | 5 | 41 | | | | |
| 13 | 21 | 8 | 201 | 4 | | | |
| 14 | 21 | 10 | 554 | 33 | 223 | | |
| 15 | 21 | 10 | 1,099 | 131 | 1,711 | 3 | |
| 16 | 13 | 6 | 1,682 | 279 | 6,881 | 54 | 977 |

## Saturation

Induct in $d$. After cancelling a unit pair of coefficient $b$, the remaining matrix is the Schur complement, subtracting $u b^{-1}v$ for the two incident entries. If cycles span an entire length in the remaining free module modulo 251 then their minor is a unit and its outgoing differential vanishes. Equality of the rational cohomology dimension with an upper bound given by the free module forces both adjacent residual ranks to vanish. Once the residual differential in a lower degree is zero, undoing the eliminations lifts every remaining coordinate there to a cycle. Only its reduction is used to evaluate the next minor.

In detail, through degree 15 each first-drop pivot maps one hook to zero hooks at length 12. In the reduced complex a zero-hook input maps to zero modulo 251. To undo a pivot of coefficient $b$, subtract the pivot source times the component along the pivot target divided by $b$. The adjustment for such an input is divisible by 251. For a one-hook input in the kernel of the first drop the same applies after compensating its zero-hook boundary by the preserving section. A vector in the image of a cancelled pivot can always be lifted by the corresponding actual boundary. Thus all zero-hook inputs and the corrected one-hook inputs used below are reductions of cycles. They need not keep precisely the same hook support over the rationals. This argument uses the **total** differential. It does not presume that preserving ranks cannot increase at a first-drop target.

At the current degree project the constructed cycles to the module remaining after unit cancellation, before assuming its differential zero. On zero hooks the projection removes precisely the incoming first-drop pivot span. On one hook it restricts to the first-drop kernel, with the section correction in the next paragraph. Terms of higher excess used as leading coordinates are unaffected in those coordinates by the chosen eliminations. The tests below span that module or compute its full rational dimension. They therefore also exclude uncomputed further drops.

**Rational systems.** The [top and one-pair equations](../so11_window_20261220/RANKS.md#two-rational-calculations-at-the-odd-lengths) now use ten, eleven and twelve open paths. In excess zero solve $\delta X=U B$ in full coordinates, where $\delta$ cuts an edge and $U$ replaces an even end by an odd one. The nine nonzero odd top systems have total dimensions $2,4,3$ at degrees $11,13,15$. At excess one use the three traceless shifts on $X$ and solve

$$
\delta X+ f C=U B
$$

with $C$ all one-pair columns, $f$ their cut. Divide by the full image $(\delta P-U L,\delta L-U M)$ for zero-leg polynomials $P,L,M$. Its rank is the number of parameter columns minus the dimension of the scalar top at that degree. For $h$ reconstructed columns, $l$ hook columns and $a$ independent hook coordinates before the first drop, the dimension is $h-l+a$. The rational reconstructions are substituted into every original equation. The 55 systems include all nonempty candidates at even degree and the [exceptional diagram](RESTRICTION.md) at 15. They give $5+33+54+14=106$. At even scalar tops marking ten edges of stable traces spans $5,41,223,977$ at degrees $10,12,14,16$ and proves those dimensions without using this gauge rank.

**Even lengths.** Apply the [slot substitution](../so11_window_20261220/OPERATIONS.md#one-exterior-pair) to the zero-hook representatives one degree lower. It replaces a slot by an exterior pair. Take the rank against one-hook coordinates, then the zero-hook rank on the kernel of the first projection. The [boundary correction](../so11_window_20261220/OPERATIONS.md#projection-and-removal-of-a-boundary) is applied before the second projection. Include all incoming first-drop columns in the zero-hook projection and subtract their rank. The totals over $d>Y$ are

| $Y$ | Zero hook reached | One hook reached | Remaining multiplicities at $q\le1$ |
|---:|---:|---:|---|
| 10 | 108 | 0 | 0 |
| 12 | 1,175 | 1,110 | 0 |
| 14 | 3,005 | 4,092 | 1 zero hook at degree 15 and 3 one-hook copies at 16 |

The exceptional four missing positions are supplied respectively by the separate 14-dimensional system and by the [mixed action](RESTRICTION.md#the-mixed-action) on the degree-15 classes. The remaining $q\ge2$ even coordinates are restrictions. At $Y=12$ a positive hook leaves length ten, where all coordinates are restrictions. At $Y=14$ it leaves twelve or ten and two positive hooks can only be two copies of $(2,1)$ at degree 16. In each case take the stable dual of the remaining class and multiply it by the prescribed closed hooks before marking. Marking none of those hooks gives the desired highest term with coefficient one. Marking any of them lowers the closed excess. For the two factors take the graded exterior square. This gives all $862+331+58+1491=2742$ higher-excess even coordinates.

**Odd lengths.** At 11 translate $(5,3,3)$ and $(3,3,3,2)$ by vertical strips. The [translation and lowering proof](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) on the ideal gives $2,5,8,10,10,6$ and attains every bound. At 15 the two rational systems suffice. At 13 the rational systems cover degrees 13 and 14. In degrees 15 and 16 the zero-hook tests give 28 and 34 independent zero-hook coordinates. The mixed action gives the **joint** ranks $75+28$ and $127+95$ in hook excesses one and two. The final 23 at $d=16,q=3$ have a length-eleven top times $(2,1,1,1)$. Use the degree-15 lifts with leading hook $(2,1,1)$ and apply dual Taylor lowering. On the hook the contraction with reinsertion has coefficient $3(2+3)=15$ by the content calculation in the linked proof. The other terms have smaller closed excess. This fills all 279 coordinates. Thus no further drop is possible.

## Products and derivatives

At even $Y$ the image of the stable cohomology in the finite complex has dimension equal to its stable dimension minus the rank of $H^Y(I)\to H^Y_{\rm stable}$. This rank equals $\dim H^Y(I)$ except for the [four deficits at length 14](RESTRICTION.md). The connecting map gives $\dim H^{Y+1}(I)$ further finite classes. At odd length it gives exactly the kernel at the next even length.

The even connected generators through eight survive. Above eight the defining skew matrix satisfies its degree-nine characteristic equation. Newton identities and translation reduce every higher even hook to products. No product of two factors outside the stable image fits, since each has length at least ten. The odd finite class at degree 15 also admits no positive factor within degree 16. Thus the [dual deletion calculation](../so11_window_20261220/RANKS.md#stable-proper-and-derivative-quotients) applies. The leading term of a positive hook is detected by deletion. At odd identity lengths there can be only one such factor. For the zero-hook calculation subtract the incoming first-drop rank from the simultaneous kernel of all scalar deletions. Those incoming boundaries delete to zero in cohomology. The resulting dimension bounds are

| Identity length | Total | Modulo products | Modulo products and all Taylor translations |
|---:|---:|---:|---:|
| 11 | 41 | 41 | 2 |
| 13 | 447 | 20 | 3 |
| 15 | 57 | 0 | 0 |

For the matching lower bound at length 13, tensor the length-eleven ideal classes with the length-two hooks. The domain has 535 allowed diagram multiplicities. Its product kernel contains one copy each on

$$
(4,3,3,2,1),\ (5,3,3,2),\ (5,4,3,1),\ (5,5,3),\ (6,4,3),\ (5,5,4).
$$

At these degrees the differences of domain and full target force the copies after removing earlier descendants. The kernel is invariant under translations and lowerings by Leibniz. The nonrow translation argument gives 108 copies with descendants, matching the deletion bound separately on every shape. Hence the product rank is $535-108=427$. The three remaining lowest copies are $(4,3,3,2,2),(6,3,3,2),(7,3,3,1,1)$. Together with the two length-eleven copies and the exceptional kernel these give six lowest multiplicities in the finite quotient.

[The native expansion](native.py) also computes the two dotted derivatives separately from all Taylor translations. It uses the two immediate parents minus the common parent on each space and quotient, omitting the unit, by the [lowering commutator](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections). The raw weights are checked by both successive strips and the power-sum characters.
