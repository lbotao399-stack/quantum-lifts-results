# Full-jet multiplicities in Schur components

The input is the public [previous full-jet census](https://github.com/lbotao399-stack/quantum-lifts-results/tree/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a/algorithms/su_full_jet_census_20261206). The weight order is dotted first. The physical level is $j=2q+a+b$ at $(a,b,i,j_\theta,k)$ of total Taylor degree $q$. The letter number is $Y$. All ranks refer to the classical complex over characteristic zero. Permanence uses the same formal supercharge and pagewise Cartan theorem as the previous census.

## Results

| Group | Level | Previously open charges | Added dimensions | All charges | Full permanent dimension |
|---|---:|---:|---:|---:|---:|
| SU(3) | 27 | 126 | 741110 | 660 | 1469532 |
| SU(3) | 28 | 243 | 1798179 | 780 | 2359698 |
| SU(3) | 29 | 420 | 3435816 | 840 | 3770472 |
| SU(4) | 25 | 102 | 875928 | 510 | 1520658 |
| SU(4) | 26 | 198 | 2040630 | 615 | 2598276 |

The new three-colour level-28 contribution has proper-product rank $1798176$. Each of the three flavour permutations of $(2,2,2,3,3)$ gives
\[
 \dim H=33997,\quad \dim H_{\rm stable}=\operatorname{rank}(\text{products})=33996,\quad
 \operatorname{rank}(\text{translations})=\operatorname{rank}(\text{translations}\cap\text{products})=15466 .
\]
This leaves **one nonstable dimension per weight, even after both dotted translations**. The quotient lies in $(5,5,2)$ at $Y=7$, negative charge conjugation. The certificate is a subspace quotient. It makes no assertion of independence under operations beyond the two dotted translations and products.

The new level-29 three-colour charges have a further 24 dimensions outside the stable image. The $(5,5,2)$ multiplicity is joined by $(6,5,1)$, also at length seven. The new four-colour charges at levels 25 and 26 are exhausted by stable products.

The manifest enumerates the newly decided charges and the remaining diagrams. The frozen old list and the manifest are disjoint. Every newly classified charge includes its full stable, proper-product, translation and intersection ranks. All of the old charges retain their previous status. Higher-level entries use the conservative source check below. The full L-B06 window remains incomplete.

## Rational ranks

Polarize Taylor slots using an ordinary even auxiliary alphabet $T$. Permutation representations over characteristic zero specialize exactly to the two even and three odd coordinates. Each relative jet of degree $k$ then contributes one odd letter in $\mathfrak{sl}_N\otimes\operatorname{Sym}^k T$. For $n_k$ letters of degree $k$, skew Cauchy gives the multiplicity of $\lambda$ as the sum over $\beta_k\vdash n_k$ of
\[
 \dim\Big(\bigotimes_k S_{\beta_k^t}\mathfrak{sl}_N\Big)^{SL_N}
 \ \dim\operatorname{Hom}_{GL(T)}\Big(S_\lambda T,\bigotimes_k S_{\beta_k}\operatorname{Sym}^k T\Big).
\]
This works on actual finite colour tensors. All trace identities, including tracelessness, have already been imposed. The ordinary charge character is computed by successive horizontal and vertical strips and checked independently by signed cycle characters.

The independent chain count in characters.py uses nonempty ordered blocks of polarized labels. For a permutation of $Y$ letters, inclusion-exclusion over its whole cycles enforces nonempty blocks. The trace on $S_\lambda$ of the remaining permutation representation is obtained by the character sum over the Taylor slots. On unrestricted colour matrices, Schur–Weyl duality gives $\sum_{\ell(\nu)\le N}\chi_\nu(\pi)^2$ for the invariant trace. Transposition interchanges the two Specht factors, giving $\sum_{\ell(\nu)\le N}\chi_\nu(\pi^2)$. Removing scalar matrices by inclusion-exclusion and multiplying the latter by $(-1)^Y$ gives the charge-conjugation trace. Averaging with the exterior sign fixes both parity dimensions at each length.

The classical differential splits one letter of order $k$ into orders $i,j$ with $i+j=k$. On symmetric tensors the Taylor map is the canonical inclusion, sending a pure power to the tensor product of pure powers. This is the divided-jet map on generating series coefficients. The colour map is the antisymmetric commutator dual. Use both orientations once in the commutator for $i<j$, and half the commutator for $i=j$.

### Finite matrices

The tensor calculations in basis.hpp, frames.hpp and map.hpp use the orthogonal Young basis. An adjacent exchange at axial distance $d$, the content of the next box minus the previous content, has diagonal coefficient $1/d$ and off-diagonal coefficient $\sqrt{1-1/d^2}$. For a horizontal or vertical strip the simultaneous $+1$ or $-1$ vector is computed by these exchanges. All dot products and dual frames use the actual norm of the chosen vector.

* Taylor edges are horizontal strips. Colour edges are one fundamental box and a vertical strip of $N-1$ boxes with the determinant line projected out. Indeed $V\otimes\bigwedge^{N-1}V=\det(V)\otimes(\mathbf1\oplus\mathfrak{sl}_N)$. Common columns of height $N$ are removed from the weight labels.
* At a split, insert one determinant column and move the input defining leg to the front. In matrix indices this introduces the sum over the contracted index of $E_{ab}\mapsto\sum_c E_{ac}\otimes E_{cb}$. Subtract the exchange of outputs. The scalar-output projections cancel. The determinant normalization is propagated across an edge by commuting the column through that edge. Naturality of the determinant flip identifies the same column at every prefix. The universal nonzero normalization of the cobracket does not affect ranks.
* For identical letters, fix a branch of the Specht module by a standard tableau. On adding one letter compress its exchange with the previous letter to the prior tableau. The diagonal values $1/d$ separate the addable corners. Right and left eigenspaces, paired by the inverse of their Gram matrix, give an embedding and projection. Passing to another removable corner uses the off-diagonal exchange divided by its coefficient. Both paths have the common two-box predecessor. This is the ordinary branching rule with an explicit matrix in each multiplicity space.
* The exterior line pairs a standard tableau with its transpose. Its sign is the sign of the tableau reading permutation. Removing the largest label contributes the parity of the number of boxes in lower rows. For a branch with fixed exposed letters, projection to the target exterior line contributes the ratio of the number of tableaux of the common shape to that of the target. Summing over removable corners on the input and both exposed corners on the output accounts for every branch. The last of $n_k$ identical input letters can be chosen with factor $n_k$. The remaining signs are the Leibniz sign and the permutation moving exposed letters into increasing jet order.
* The recursion in map.hpp keeps just the exposed edges. A common input letter is expanded by its embedding, braided past the exposed edges, and projected by the target frame. A target-only event removes one exposed edge. The source-only event introduces the two split edges. Colour and Taylor transfers are combined by a tensor product. The smaller test at $(5,5,2)$ checks $Q_0^2=0$ by actual matrix multiplication at the relevant length, as does the finite product check for $(4,3,3,3)$.

No characteristic-zero rank is inferred from a zero residue. The square roots used at the chosen primes lift to units in the corresponding $p$-adic field whenever a swap is allowed. Different square-root signs amount to tableau basis signs. All compressed corner eigenvalues remain separated and all local inversions are checked. The projector spaces therefore lift over the local ring. A nonzero modular determinant bounds the rational rank below, since extending the original rational complex to a characteristic-zero splitting field preserves rank.

If $r_Y$ is the rank of a selected minor at length $Y$, the upper bound on cohomology is $\dim C_Y-r_{Y-1}-r_Y$. The pivot rows of the incoming map can be omitted as outgoing columns. Their coordinates are spanned by the incoming image and $Q_0^2=0$. For the rows marked maximal, the [maximal-length theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a/algorithms/su_full_jet_census_20261206/README.md#all-maximal-length-classes-and-their-perturbative-fate) identifies top cohomology with diagonal invariants. The colour shape $\lambda^t$ has $\lambda_1>N-1$ rows, so it vanishes on the Cartan and the last incoming rank equals the entire top dimension.

The sum of the length bounds equals the sum of the absolute Euler characteristics in the two conjugation sectors in every reported new diagram. All bounds are equalities. At every length the surviving parity is $(-1)^Y$. This proves closure and nonexactness at the level of the whole quotient. To reconstruct representatives, use the rational kernel of the outgoing map on the complement of the incoming pivot coordinates. A kernel vector there cannot be in the image because restriction of the incoming image to its pivot rows is injective. The same construction over the splitting field descends by row reduction in the rational trace complex.

## Products and the exceptional quotient

Use the Taylor coefficients of $\operatorname{Tr}(d\Psi)^b$ for $2\le b\le N$. Differentiating $\Psi^2$ gives the commutator in the trace, so these forms are closed. The earlier [single-graviton and marked-product argument](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a/algorithms/su_full_jet_census_20261206/README.md#permanent-taylor-hook-classes) supplies their formal completions. Independently of the modular calculation, each such product is a stable class or zero. Primitive length $b$ at Taylor degree $k$ is supported at $(k-b+1,1^{b-1})$. The extra column in $\operatorname{Sym}^{k-b}T\otimes\bigwedge^b T$ is killed because antisymmetrizing a derivative and its own symmetric jet slot gives zero.

For the Cartan evaluation use a Fourier basis on the $N$ diagonal entries. The traceless directions have nonzero indices modulo $N$. Up to the common trace scalar, the symmetric colour coefficient is one when their sum is zero modulo $N$, zero otherwise. These integral arrays can be reduced at either prime. They represent a change of basis over a cyclotomic extension, so rational ranks are unchanged. A primitive product adds $b$ marked letters to the previous tableau. The extra $k-b$ labels form a horizontal strip and the $b$ derivative labels a vertical strip. Move one mark to each jet and project to symmetric jets. For sorted jet orders $c_1,\ldots,c_b$, the coefficient is $\prod_i c_i/\prod_k m_k!$, omitting the common $b!$, where $m_k$ counts equal orders. This gives exactly the differentiated pure-power coefficient and the number of assignments. Project the resulting exterior product by the same branch formula as for the differential. Keeping an independent set at each intermediate step only restricts the resulting lower bound.

At $(4,3,3,3)$, length nine, the previously known multiplicity is two. The Cartan rank is one. Direct finite-colour products together with the incoming map have rank at least $1570$ in a $2900$-dimensional space, with incoming rank $1568$ and outgoing rank $1330$. The joint determinant residues $4658$ and $14607$ at $10559$ and $15791$ establish that both classes are proper products. The finite-colour mode uses the unique symmetric invariant of degree two or three on $\mathfrak{sl}_3$ in place of the Fourier tensor.

At $(4,3,3,3,1)$, length nine, the Cartan rank is fourteen. In the finite calculation the joined minor of order $5338$ has determinant $8991$ modulo $10559$. Its product contribution is $5338-5323=15$ and the cohomology bound is $12515-5323-7177=15$. This proves the entire proper-product rank here.

For $(5,5,2)$ the full lengths are fixed by the following minors and the parity Euler characteristics $-11,16$.

| $Y$ | $\dim C_Y$ | outgoing | cohomology | Cartan products |
|---:|---:|---:|---:|---:|
| 3 | 4 | 4 | 0 | 0 |
| 4 | 76 | 72 | 0 | 0 |
| 5 | 547 | 474 | 1 | 1 |
| 6 | 1836 | 1350 | 12 | 12 |
| 7 | 3191 | 1832 | 9 | 8 |
| 8 | 3152 | 1316 | 4 | 4 |
| 9 | 1816 | 499 | 1 | 1 |
| 10 | 586 | 87 | 0 | 0 |
| 11 | 93 | 6 | 0 | 0 |
| 12 | 6 | 0 | 0 | 0 |

The finite joined minors at length seven also give $1358-1350=8$. An independent **upper bound** is essential here.

1. All proper factors have degree at most ten. The only nonstable degree-ten possibility is $(5,5)$. The residual shape of two boxes in the third row is horizontal, whereas the only nonzero degree-two class is $(1,1)$. The Littlewood–Richardson coefficient is zero. Smaller factors lift by the previous census. Conversely a non-hook stable class is a product by the stable cyclic-partition computation. Connected stable classes are the single-trace hooks, realized by the indicated differential forms. A factor of length at least four has at least four rows, excluded by the three-row target. Thus the only possible lengths are $2+2+3$.
2. The two length-two factors commute. For their ordered degrees $i\le j$ and the length-three degree $12-i-j$, the multiplicities of $(5,5,2)$ for $(i,j)=(2,4),(2,5),(3,3),(3,4),(3,5),(4,4),(4,5)$ are $2,1,1,3,1,2,1$. They sum to $11$. The function formal_dimension computes them by character induction, using the symmetric square when $i=j$.
3. In length five, the product candidate counts for $(5,2,1),(4,2,2),(4,2,1)$ are $4,3,3$. Their Cartan minors have ranks $3,2,2$, equal to their full rational cohomologies by separate adjacent-rank calculations. Each one-dimensional kernel in these lists of candidates is therefore a true cohomological relation at three colours. A pivot minor of full rational rank lifts the modular kernel basis by solving with the same free coordinates.
4. Multiply each relation by a length-two component, of degree four, four and five respectively, and project to $(5,5,2)$. To prove that their span in the **formal** product space has dimension at least three, evaluate those very coefficient combinations on four-colour diagonal variables. The joint minor of order three is $6755$ modulo $10559$ and $13924$ modulo $15791$. The same lists are used on both sides before taking the kernel. A common trace factor in either colour does not change those kernel coordinates. Linear independence after one evaluation proves linear independence before specialization. All these combinations vanish in the three-colour cohomology by the product rule.
5. Hence the image has rank at most $11-3=8$. The lower bound is eight. The nonstable quotient has dimension $3191-1350-1832-8=1$.

For $(6,5,1)$ the nonzero cohomology dimensions at $Y=4,5,6,7,8$ are $2,2,12,7,5$. The Cartan products give $2,2,12,6,5$. At length seven the count is
$$
4479-2058-2414=7.
$$
The possible $(5,5)$ factor now has nonzero Littlewood–Richardson coefficient with $(1,1)$. Its only nonstable copy is itself at length seven, by the [primitive three-colour calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a/algorithms/su_full_jet_census_20261206/README.md#the-primitive-three-colour-class-at-level-24). Multiplication by a positive factor cannot produce this length. The same formal product count, for the same degree pairs listed in step 2, gives $1+1+1+2+1+1+1=8$. Projecting the lower relations to $(6,5,1)$ gives a rank-two minor on the four-colour Cartan, with residues $3023$ and $2657$. The stable and proper ranks therefore equal $8-2=6$, leaving $7-6=1$ nonstable dimension.

At $(7,5)$, $Y=7$, the finite bound gives $2081-1086-994=1$. A product of hooks of length at most two has even total length since tracelessness eliminates length one. A longer hook has at least three rows, which cannot fit in this shape. As before, the nonstable $(5,5)$ factor would already have length seven. Thus the proper and stable ranks are both zero here. Its other lengths have full product rank. This calculation and the remaining two-row and three-row tests close the three-colour degree-twelve diagrams in the window at the classical level.

## Formal pages and translations

Each previously certified positive charge has its old formal dimension. In the additional weights, the old summands have stable and product ranks fixed by the earlier character table, supplemented by the three previously unexhausted product tests $(6,2,2,2),(4,3,3,3),(4,2,2,2,2)$ as applicable. The hook representatives and finite-colour graviton products have closed completions. For the excess copies at degree twelve, all positive-order targets have degree at most eleven and injective Cartan restriction at three colours by the previous census. The pagewise theorem annihilates every outgoing map. An incoming order $r$ must start at $(a-r,b-r,i+r,j_\theta+r,k+r)$. The verifier counts a new charge only if every such source has been classified before or has the outgoing argument just given.

The [translation Ward identity](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a/algorithms/su_full_jet_census_20261206/README.md#translation-ranks-modulo-proper-products) gives the rank of the two dotted translations as the sum of the two single-parent dimensions minus the common-parent dimension. Applying it to proper products gives the intersection rank. The manifest subtracts both images and adds their intersection. Missing parents outside the nonnegative cone contribute zero. Unknown in-cone parents prevent the corresponding charge from being counted.

## Replay

From this directory, Python 3.10 or later and a C++17 compiler suffice. Place the old data folder from the pinned revision at the indicated path. The first command checks the signed characters, rank squeezes, proper-product bounds, native weights and manifest. The second additionally reconstructs every raw matrix receipt and checks its SHA-256, including every pivot index and every determinant residue.

~~~sh
python3 -B verify.py --prior ../su_full_jet_census_20261206/data
python3 -B verify.py --prior ../su_full_jet_census_20261206/data --replay
~~~

The raw streams are also reproducible one job at a time. Use census.cpp for cohomology and lower checks and products.cpp otherwise. Pass the prime, colour number and the argument list from the receipt, inserting the word finite before the diagram for a finite job. An integer following a diagram and a colon supplies the independent top-chain dimension. The verifier compares it to the character. The paired product calculations use different fields and the same implementation. The later level extensions also use single-prime lower bounds when the independent rational upper bound matches. The relations jobs include the initial argument relations in their stored argument lists. The CPU-specific dot-product path has a scalar fallback. Its signed 16-bit inputs are centred, panel lengths keep the sums below the signed 32-bit limit, and the final residues are obtained by integer subtraction. At the listed primes the floating quotient error is less than one fourth before nearest-integer rounding, so one sign correction gives the exact field representative.
