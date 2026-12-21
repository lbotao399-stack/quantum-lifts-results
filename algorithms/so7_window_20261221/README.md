# All $SO(7)$ Taylor jets through level 27

[Native rows](data/so7.csv.gz) · [Diagrams](data/so7.json.gz) · [Level totals](data/levels.csv) · [Checks](receipt.txt) · [Paired sector](../so_sp_product_map_20261221/README.md)

Use the [relative trace complex](../so11_window_20261220/README.md) with the divided-jet split $Q_0\Psi=[\Psi,\Psi]/2$. In dotted-first order $(n_+,n_-;\theta_1,\theta_2,\theta_3)$ put $d=n_++n_-+\theta_1+\theta_2+\theta_3$. Take every $j=2d+n_++n_-\le27$, every length $0\le Y\le d$ and the unit. Reflection acts by $+1$ since its negative has the same adjoint action.

| Native count | Multiplicity |
|---|---:|
| Charges | 4,763 |
| Length blocks | 50,482 |
| Blocks supporting cohomology | 12,706 |
| Cochains after finite relations | 467,126,736 |
| Classical cohomology | 4,444,514 |
| Image of stable traces | 4,442,807 |
| Proper products | 4,435,259 |
| Outside the stable image at length eight | 1,284 |
| Outside the stable image at length ten | 423 |
| Modulo stable classes and proper products | 1,284 |
| Modulo those two spaces and all Taylor translations | 64 |

The last line is one transposed Taylor diagram $(3,3,3)$ with all its weights. The 423 directions at length ten are products. Odd lengths have zero classical cohomology throughout this range. These are classical counts.

## Identity calculation

Let $C$ be the stable trace complex and $I$ the kernel of evaluation at seven colours. Use the [opened-edge resolution](../so11_window_20261220/RESOLUTION.md#exact-resolution-by-opening-edges) and [slot operations](../so11_window_20261220/OPERATIONS.md) with eight marked edges. The sign twist on defining indices gives paired rows with first row at least eight. The dominance estimate uses $Y-8\le5<8$. The independent Weyl calculation starts at twice the Weyl vector $(5,3,1)$, uses the 18 roots and the three zero weights, and agrees on every cycle type through degree 13. The transposed Taylor diagrams $t$ have fourth row at most two and $2d+|t_{>3}|\le27$, with $|t_{>3}|$ the size below row three.

There are 275 diagrams, 161,613 identity cochains before native expansion and 102,325 coordinates after taking homology of adjacent joins. Write $p$ for the number of odd ends and $q$ for the excess on the positive closed hooks. The original length is $Y=d-p-q$. Eliminate unit pairs preserving $q$, first without positive hooks, leaving 786 coordinates, then tensor with all positive hooks. A second count by auxiliary spin gives the complete dimensions before this elimination. In the first drop $q=1\to0$, denote the target by $(t,p)$. The nonzero ranks in both sections are

| $p$ | Diagrams, each of rank one unless specified |
|---:|---|
| 2 | $(3,3,3,2,1)$, $(4,4,3,1)$, $(5,4,3)$ |
| 3 | $(4,4,4,1)$, $(5,4,4)$, $(5,5,3)$, $(6,4,3)$, $(5,4,3,1)$ of rank two |

All nine pivots land at $Y=10$. After removing them the following are upper bounds on the identity cohomology, summed over diagrams without their weight multiplicities.

| $Y$ | $d=8$ | 9 | 10 | 11 | 12 | 13 | Total |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 4 | 9 | 13 | 14 | 13 | 0 | 53 |
| 9 | 0 | 1 | 2 | 3 | 4 | 1 | 11 |
| 10 | 0 | 0 | 24 | 112 | 298 | 283 | 717 |
| 11 | 0 | 0 | 0 | 0 | 3 | 5 | 8 |
| 12 | 0 | 0 | 0 | 0 | 102 | 568 | 670 |

### Saturation

The [two sections and rational lifting argument](../so9_window_20261221/RANKS.md#saturation) apply with eight marks. At primes 251 and 239 the denominators of the symmetrizers through 26 endpoints, the hook and spin projectors and the opening homotopies are units. Work over the rationals localized at the first prime. Cancel the displayed units by Schur complements. Induct in total degree. Once the remaining differential vanishes in a lower degree, all lower free coordinates lift to rational cycles with the specified reductions. A full minor of actual cycles in the current remaining module forces its outgoing differential to vanish. For a one-hook input compensate the first drop by the preserving section before projecting. For a zero-hook input remove the incoming pivot columns. This procedure tests the total complex.

* **Even lengths.** Marking the scalar words gives $4+24+102=130$ independent top restrictions from $H(C)^*$ to $H(I)^*$. The one-pair operation on the preceding degree commutes with marking. At lengths $8,10,12$ the successive zero-hook ranks after the one-hook projection are $49,295,292$. The one-hook ranks are $0,277,276$. These span all coordinates of excess zero and one on closed hooks. The 121 remaining even coordinates have length ten and one positive hook of length two and excess two or three. Multiply each length-eight stable dual lift by this hook. Marking none of its edges preserves the leading term with coefficient one. Marking any of them decreases the closed excess. Thus restriction is onto at every even length.
* **Length nine.** The sole degree-nine copy $(3,3,3)$ solves the rational equations with eight marks. Its lowerings vanish. The [translation and contraction calculation](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) for a nonrow polynomial gives one copy per allowed vertical strip. This gives $1+2+3+4+1=11$, including exactly the single admitted strip at degree 13.
* **Length eleven.** At degree 12 use the [rational one-pair system](../so9_window_20261221/RANKS.md#saturation) with eight, nine and ten paths. The eight tested systems in degrees 10 and 12 include the three first-drop cancellations at $p=2$. Their rational dimensions, after the full gauge image and the projection on closed hooks, sum to $2+3=5$. The three length-eleven copies have shapes $(4,3,3,2),(4,3,3,1,1),(5,3,3,1)$. At degree 13 the [mixed operation](../so9_window_20261221/RESTRICTION.md#the-mixed-action) on degree 12 gives joint ranks $2,1,0,1,1,0$ on $(5,4,3,1),(6,3,3,1),(6,4,3),(4,4,4,1),(5,4,4),(5,5,3)$. They exhaust the one- and two-hook-excess coordinates after the first drop. No zero-hook coordinate survives at this length.

The rational systems and the spanning minors therefore attain every bound. [pages.py](pages.py) checks the required input lists against the complete character table, including zero ranks.

## From identities to finite classes

Dualize the even restriction surjections. At even $Y$ the long exact sequence of $I\to C\to C/I$ gives
$$
\begin{aligned}
\dim\operatorname{im}\big(H^Y(C)\to H^Y(C/I)\big)&=\dim H^Y(C)-\dim H^Y(I),\\
\dim H^Y(C/I)&=\dim H^Y(C)-\dim H^Y(I)+\dim H^{Y+1}(I).
\end{aligned}
$$
At odd $Y$ the stable cohomology vanishes and the next map of the ideal is injective. The connected generators through six have no identities. Cayley–Hamilton, Newton reduction and translation turn higher connected traces into proper products.

For the additional quotient, multiplication by a stable cycle commutes up to the graded sign with the connecting map. Length nine in the ideal has no possible lower factorization. At length eleven every coordinate has positive closed excess. It consists of a length-nine coordinate with a length-two positive hook. Deleting that hook on the dual reads the highest closed excess, with its multiplicity. At excess two the terms of lower closed excess are already tested by the single-pair deletion. This is the triangular [proper-product test](../so11_window_20261220/RANKS.md#stable-proper-and-derivative-quotients). The zero-hook space is empty, so the simultaneous deletion kernel is zero. This proves that the finite length-ten quotient is entirely a product image. Two factors outside the stable span already require length 16. For the dotted derivatives the two immediate parents minus their common parent give the native column by the [lowering identities](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections).

## Reproduction

Run from this folder with Python assertions enabled.

~~~sh
python3 -B audit.py
python3 -Bu run.py
~~~

The [short check](audit.py) expands every diagram, verifies all 50,482 rows, both derivative intersections, level coverage and digests with the standard library. The [rebuild](run.py) uses the nine-colour source list followed by [the seven-colour changes](so7.patch) in a fresh temporary directory. Use Python, python-flint, C++20, GMP with C++ bindings, zlib, patch and Accelerate or OpenBLAS. The native calculation compares every cochain count with an independent power-sum expansion and the stable multiplicities with the graded product recurrence. The [receipt](receipt.txt) records the source hashes, ranks and output hashes.
