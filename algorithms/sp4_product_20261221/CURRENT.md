# Two independent first images at nine colours

[Registered test](DUALITY_TEST.md) · [The complete block](RANKS.md) · [Ordinary trace expansion](terminal.py) · [Labelled calculation](labelled.py)

Use the [ordered relative charge and Taylor identities](../n4_d2_20261219/WARD.md), the [page product and derivation](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) and the [orthogonal current](../orthogonal_current_20261220/PAIR.md). The induced first differential $d_1$ kills the stable image. For the source of flavour type $(5,3,3)$ at length ten the multiplier of the singly marked coefficient there is

$$
(9-11+1)\,3(3+1)(5+2)=-84.
$$

Its image at transposed Taylor type $(4,2,2,2)$ is nonzero. The two dots in the singlet can be treated as two copies of the fourth ordinary label by stripping the exterior signs. For the full [polarization and inverse](../transfer_20261212/SP.md#1-exact-test-on-the-identity-complex), insert the two distinct dotted labels with their external odd parameters and take the ordered coefficient. The inverse on the extremal line divides by the two polarizations.

## Multiplication before translation

Multiply the source by $\operatorname{Tr}(X^2)$ for the first scalar $X$. Its first image is the same quadratic times the marked coefficient with multiplier $-84$. We must test the product in the finite quotient. At degree and length twelve, type $(6,2,2,2)$ has stable multiplicity five and finite image three by [the rational table](../so9_window_20261221/RANKS.md). Thus **all** terminal relations span two directions there. Ordered traces suffice since a commutator of adjacent singles is a classical boundary and every such split dies on ordering.

Take the [orthogonal pencil](../orthogonal_current_20261220/IDENTITIES.md#the-connecting-map) with three auxiliary rows $U$, Gram entries $G_{ij}=\operatorname{Tr}_2(U_i U_j)$ and Pfaffian $P$. Here $i,j$ label rows of traceless two-by-two matrices. Use the [mixed insertion](../orthogonal_current_20261220/PAIR.md) with coefficient $P_t$ and the ordered quadratic $S=\operatorname{Tr}(LM)$ of the two first gauginos $L,M$. The three columns are the following ordinary constant-coefficient differentiations at zero, with the subscript on $P_t$ denoting the mixed derivative.

| Column | Differential polynomial in the three markers | Act on | Multiply by |
|---|---|---|---|
| 1 | $G_{11}^2(\det U)^2$ | $P$ | $S$ |
| 2 | $G_{11}^2(\det U)^2$ | $P_t$ | 1 |
| 3 | $G_{11}(\det U)^2$ | $P_t$ | $\operatorname{Tr}(X^2)$ |

Columns one and two are identities since their Pfaffian degrees are 10 and 11, both greater than nine. The mixed insertion counts one path, two letters. Column three is the test of the multiplied image before the nonzero current multiplier.

For a trace-length partition with parts $l_i$ introduce one ordinary four-component test vector per trace. Take the square of the determinant of the first four vectors. Multiply by the first component of each vector to power $l_i-2$ for the first four and $l_i$ for the rest. These are highest tests of weight $(6,2,2,2)$ since the determinant has weight $(1,1,1,1)$ and there are four extra first labels. Symmetrize equal-length factors. For the multiset of trace contents, each content $m$ a four-entry multiplicity tuple, divide by the component multinomial of every trace. Also multiply by

$$
\frac{\prod_{\substack{m\\\mathrm{distinct\ contents}}}
(\#\text{ traces of content }m)!}
{\prod_{\substack{l\\\mathrm{distinct\ lengths}}}
(\#\text{ traces of length }l)!}.
$$

Indeed the denominator counts all permutations of equal lengths, the numerator the stabilizer. Leaving out the stabilizer changes the test. The result below uses the full orbit multiplicities.

[terminal.py](terminal.py) expands the exponential of the trace logarithm. For a commuting traceless pencil entry $B$, $B^2=\operatorname{Tr}_2(B^2)1_2/2$. Hence a circle of even size $l$ contributes the coefficient of $-(\operatorname{Tr}_2(B^2)/2)^{l/2}/l$. A marked circle with $l$ other slots contributes twice the corresponding power, including $l=0$. Only terms with enough trace factors to enter the tests need be retained. [labelled.py](labelled.py) instead pairs the individual slots and averages over the positions of the two marked labels and the optional spectator. For the three trace-length lists $(2,2,2,2,2,2)$, $(6,2,2,2)$ and $(4,4,2,2)$ both algorithms give

$$
\det\begin{pmatrix}
126/5&252/5&-6\\
7056/5&16128/5&-12\\
588&2016&-5
\end{pmatrix}=-27433728/5 .
$$

Thus the first two columns exhaust the relation space in this type, and the third survives.

## The two maps

The first differential commutes in the graded sense with Taylor translations and intertwines the two odd substitutions on classical cohomology by the [Ward identity](../n4_d2_20261219/WARD.md). Its degree character subtracts one box from each of the first three rows and adds a two below them. At each nonzero irreducible source line this carries the entire covariant module with the fixed weight shift. The two target types just proved occur at terminal length. There is no smaller Taylor degree at that length. The first-row translation has lowering composite $10-4=6$ and $12-6=6$ respectively by the [translation commutator](../su_windows_20261220/PROOF.md#taylor-lowering). It cannot kill either class.

| Length | Translated source | Translated target | Dotted counts in the tested source | Dotted counts in the target |
|---:|---|---|---|---|
| 10 | $(6,3,3)$ | $(5,2,2,2)$ | $(2,2)$ | $(3,3)$ |
| 12 | $(8,3,3)$ | $(7,2,2,2)$ | $(0,0)$ | $(1,1)$ |

At length ten branch to the dotted singlet by the two vertical strips. The component $(6,1,1;2,2)$ occurs once and maps to $(5,0,0;3,3)$. At length twelve use the compact top itself. These nonzero images lie in distinct slots and give rank two. [The complete table](RANKS.md) bounds the rank by $528-526=2$. All 573 incoming classes have closed stable completions. Every remaining middle class comes from the stable span and has no outgoing map at any order. The same statements in the symplectic complex follow from its full length-eleven [survival proof](../sp4_quantum_checkpoint_20261204/SURVIVAL_PROOF.md) and its 525 stable directions.
