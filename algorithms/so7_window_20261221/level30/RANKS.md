# Orthogonal cohomology at level 30

[Result](README.md) · [Verification](verify.py) · [Data by diagram](data/so7.json.gz) · [First maps](RING.md)

Write $C$ for the universal trace complex, $I$ for the ideal of identities on specialization, $Q_0$ for the classical split and $Y$ for letter number. In transposed Taylor diagrams $A=1,B=2,\ldots$ denote the row lengths. For total degree $d$ the least level is $2d$ plus the number of boxes below the first three rows. Row four has length at most two. The [two-strip enumeration](../../so7_sp3_29_20261221/native.py) gives $358+66=424$ diagrams. The earlier 72,265 native length rows are preserved. Including the new rows there are 86,135.

For the finite complex use the exact sequence of $I\to C\to C/I$. At each diagram the stable image at length $Y$ has dimension
$$
\dim H^Y(C)-\dim H^Y(I)+
\dim\ker\big(H^Y(I)\longrightarrow H^Y(C)\big).
$$
To obtain $\dim H^Y(C/I)$ add the analogous kernel dimension at $Y+1$. In particular $H^{11}(C)=0$ makes the finite length-eleven test precisely a test of the kernel at twelve.

## Bounds from the identity complex

Use the [eight marked edges](../README.md#identity-calculation) and the [opening calculation through 29](../../so7_sp3_29_20261221/CLASSICAL.md#seven-orthogonal-colours). The one-part range extends through $15-8=7<8$. The matching loss and signed Weyl dimensions agree at each cycle type. As in the [unit cancellation argument](../../so9_window_20261221/RANKS.md#saturation), cancel pairs over the rationals localized at 251, repeating the tests at 239. The symmetric group denominators through 30 endpoints are units. In the dual complex take homology for adjacent joins first. Let $p$ count the odd open ends and $q$ the excess of Taylor slots on positive closed hooks, so $Y=d-p-q$. Cancel the preserving cut before the drop from $q=1$ to $q=0$. Include its section correction wherever a later operation acts. In lower degrees already saturated, every remaining coordinate lifts to an actual cycle over the local ring.

[The replay](replay.py) rebuilds the ordinary dimensions and all new drops. It checks the same projections with both section choices ([251](data/endpoint-251.txt), [239](data/endpoint-239.txt)). The pure ordinary multiplicities before adjoining positive hooks sum to 2,805. At length thirteen the only possible new residuals have $q=2$. The [two adjacent ideal minors](data/third.txt) sum to the full cochain dimension.

| Diagram | Before this test | Incoming to 13 | Outgoing from 13 | Dimension at 13 |
|---|---:|---:|---:|---:|
| GDD | 2 | 9,904 | 6,664 | 16,568 |
| FED | 1 | 12,560 | 8,171 | 20,731 |
| FFC | 1 | 8,302 | 5,598 | 13,900 |

Thus these four residuals disappear. At degree fifteen a length-fourteen residual has total excess one. The scalar and one-pair projections there attain their bounds, so this cancellation is against length twelve. The remaining ideal bounds, in Taylor multiplicities before weight expansion, are

| $Y$ | 8 | 9 | 10 | 11 | 12 | 13 | 14 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Through 29 | 63 | 13 | 1,227 | 33 | 2,567 | 0 | 333 | 4,236 |
| Through 30 | 67 | 15 | 1,602 | 59 | 4,356 | 0 | 1,930 | 8,029 |

## Saturating the bounds

The nonrow [translation and lowering argument](../../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) applies on the ideal and on its cohomology kernel in $C$. Take bottom copies one degree at a time, quotienting by earlier translation modules. Each contributes once for every vertical strip in the retained window. For nine the two new copies $CCCAAAA,DDDAA$ come from $CCC$.

At eleven the following are the new bounds. The second line counts vertical extensions of all bottom copies from lower levels. The third counts the joint [mixed substitution](../../so9_window_20261221/RESTRICTION.md#the-mixed-action) ranks at closed excess one and two. These two lines are overlapping lower bounds.

| Diagram | CCCBAA | DDDAA | DDDB | EDCAA | EDCB | FCCAA | FCCB | EEE | FED |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Bound | 1 | 4 | 4 | 7 | 4 | 3 | 1 | 1 | 1 |
| Inherited | 0 | 3 | 3 | 6 | 4 | 3 | 1 | 1 | 1 |
| Mixed | 1 | 3 | 3 | 5 | 4 | 2 | 1 | | |

For $CCCBAA$ the mixed column is sufficient. For $DDDAA,DDDB,EDCAA$ the new $q=3$ direction is a single $BAAA$ hook on the earlier length-nine class. On this hook contraction followed by reinsertion has coefficient $3(2+3)=15$. Terms acting elsewhere have smaller closed excess. Thus applying dual Taylor lowering to the spanning $q=2$ inputs gives the new projection, as at [EDDA](../../so7_sp3_29_20261221/CLASSICAL.md#seven-orthogonal-colours). At $EDCAA$ the zero-hook direction is the translate of the [rational $ECCAA$ class](../../so7_sp3_29_20261221/CLASSICAL.md#seven-orthogonal-colours) in the quotient by quadratic products. Indeed the product submodule is preserved by lowering, and the bottom quotient copy has no predecessor. Deletion of a positive hook vanishes on its dual annihilator. This separates the zero-hook line from the six positive-hook projections. Equivalently the inherited six include this independent line, and the mixed and $q=3$ tests exhaust the six positive-hook projections.

For clarity on possible incoming boundaries in this argument, work on the dual. The even tests adjacent to the four diagrams just using mixed columns span their entire remaining even modules by cycles. Thus they give no incoming differential. At the other five diagrams the inherited bound alone saturates eleven and excludes either adjacent cancellation. This also proves the requisite ideal ranks before using the length-eleven **finite** tests below.

For the even projections use the [scalar and corrected one-hook tests](../README.md#saturation). At twelve the [two-substitution test](../../so7_sp3_29_20261221/CLASSICAL.md#two-substitutions-at-closed-excess-one) first separates the two positive $BA$ factors from the single $BAA$ or $DAA$ contribution. Where needed the additional one-hook ranks are compared on their own with the bound. No sum of ranks on overlapping trials is used. For $q\ge2$ mark none of the positive hooks to read the product with a lower scalar restriction. Marking a positive hook lowers the closed excess. At $Y=12,d=15$ a remaining positive part of excess three can have one, two or three hooks. The complementary lengths are at most ten, where restrictions are full. The single excess-two hook with complementary excess one also uses those earlier restrictions. At fourteen only excess zero and one occur. The [auxiliary quartic test](quartic.py) gives a minor of size 323 in 378 trials. This minor is not used to assert a rational nullity.

The verifier checks the restrictions directly except at the fourteen entries listed in [the independent finite test](finite.py). In the recursion omit every unresolved parent at a one-hook input, including the old $GBBB,FCBB,ECBBA$ and the new $DCBBB,EBBBB$. The remaining unresolved cases are decided by the following direct bounds.

## Fourteen finite tests

[Finite colour paths](../../adjoint_paths_20261222/table.py) with the $B_3$ roots give rank lower bounds on both incident splits at eleven. The residual upper bounds after subtraction are

| Diagrams | Upper bound per diagram |
|---|---:|
| IF, GGA, EEE, EEBB, GDD, FED, FFC | 0 |
| EBBBB, DCBBB, HBBB, FCCB, EDCB | 1 |
| GCBB, FDBB | 2 |

[All 28 calculations](data/finite.txt) include the complete lengths ten and twelve. Lower bounds use the maximum of the inherited kernel, the ideal dimension plus the diagonal rank minus the universal dimension, and the following independent ideal calculation.

At length twelve the order-one supercharge coefficient $Q_1$ anticommutes with $Q_0$. Its induced map on $H(C)$ is zero by the closed lifts of the universal hooks. Hence on ideal cycles its image lies in the kernel in $H(C)$ at the target. [The three-pair test](remainder.py) uses the full source split, testing first images on cycles supported modulo the prime on three exterior pairs. To lift a cycle, keep its free coordinates and solve on a unit minor of the **full** split. A lift can have other packet coordinates divisible by the prime. The target annihilator lifts by the full incoming rank. These ideal ranks follow from the ideal bounds just proved and the adjacent minors, independently of the unknown finite kernel at twelve. In particular the bound four at $EDCB_{11}$ uses the translations of $DCCB,ECCA,DDCB,EDCA$. The bound one at $FCCB_{11}$ uses $ECCA$.

| Source at 12 | FED | GDD | GEC | HDC | ICC | FFC |
|---|---:|---:|---:|---:|---:|---:|
| Target at 12 | EDCB | FCCB | FDBB | GCBB | HBBB | EEBB |
| Rank lower bound | 1 | 1 | 2 | 2 | 1 | 0 |

At $EEBB$ use the zero upper bound on finite cohomology. For $EBBBB,DCBBB$ the ideal dimension is five and the universal dimension four. The nonzero minors above and the dimension bounds now attain every finite upper bound. This determines the ranks without using any equality between the two gauge groups.

## Proper products

For the orthogonal quotient in length ten delete a quadratic hook in the dual ideal at eleven. Every positive-hook projection is detected by deletion, in descending closed excess. The [six bottom relations](../../so7_sp3_29_20261221/CLASSICAL.md#products-and-translations) leave exactly the vertical extensions of $ECCAA$ outside products. The dimension check in [verify.py](verify.py) tensors each length-nine identity with every quadratic hook and subtracts the six relation modules by Pieri. No second unmarked factor fits. The first odd finite class has level 28 and the lightest positive factor has level four. Newton reduction and translation leave just the connected rows of lengths two, four and six modulo products in the stable image. For the derivative quotients use the [intersection of the dotted translations](../../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections). The [native ledger](data/so7-levels.csv) retains both dotted variables.
