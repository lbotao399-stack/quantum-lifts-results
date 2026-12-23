# All Taylor components and the two neighbouring maps

[Result](README.md) · [Diagram ledger](rank6.csv) · [New matrices](minors.csv) · [Orthogonal witnesses](FIRST.md)

## Universal multiplicities

Use the [native charge equations](../su3_window_20261221/PHYSICAL.md#complete-harmonic-spaces). Write $s$ for either dotted count, $d$ for the sum of the five entries of the flavour-first weight, $Y$ for letter count and $e=d-Y=2J_L$ for excess. At fixed $R_i+J_L$ and $J_R$ the only possibilities are
$$
(2r-1-s,4-s,3-s;s,s),\quad d=2r+6-s,\quad Y=d-e,\quad 0\le s\le3 .
$$
Use $e=3,2,1$ for the incoming, middle and outgoing spaces. Include every other length of the trace identity complex when determining their classical ranks. In the transposed Taylor diagrams the three flavour labels have horizontal strips and the two dotted labels have vertical strips. An ordinary exterior packet of $k$ distinct polarized slots represents a jet of size $k$. Its polarized parity is $k-1$ modulo two. Work on ordinary slot multiplicities before the parity specialization as in the [identity calculation](../transfer_20261212/SP.md#1-exact-test-on-the-identity-complex).

By the [circle homology calculation](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations), one universal trace of even length $Y\ge2$ gives the hook $(Y,1^e)$ and odd lengths give zero. For every hook weight of multiplicity $m$ let $z$ be its ordinary monomial in the five weights and the excess. Include $(1-z)^{-m}$ for even total flavour count and $(1+z)^m$ for odd. The coefficient at the displayed weight and excess, summed over $s$, defines the universal dimension at each rank and spin. [magnetic.py](magnetic.py) takes a logarithmic derivative in total Taylor degree. [review.py](review.py) multiplies the factors directly at rank six.

## From finite identities to the physical spaces

Use the universal traces $C$, the kernel $I$ of finite evaluation and the classical split $Q_0$. At fixed Taylor diagram let $H^Y$ denote classical cohomology at length $Y$. The exact sequence of $I\to C\to C/I$ gives two numbers to apply to the universal dimension at $Y$.

* Subtract the image rank of $H^Y(I)\to H^Y(C)$.
* Add the kernel dimension of $H^{Y+1}(I)\to H^{Y+1}(C)$. This counts classes outside the classical marked span.

At odd length this map into stable cohomology vanishes. At even length in these blocks it is injective with **one exception**. In $Sp(r)$ at diagram $(2r-1,2,2,2)$ and length $2r+4$ its kernel has dimension one. At rank four this follows from the [four-plane calculation](../sp4_product_20261221/RANKS.md). The cochain dimensions of this diagram do not change from rank four onward after shifting its first row. Projected deletion below gives an upper bound of one on the kernel. The nonzero [protected remainder](../sp_product_family_20261221/CONTACTS.md) attains it at every rank. The earlier computation proves nonvanishing on this precise multiplicity. Its compact weight contributes once here by removing two vertical strips and three horizontal strips.

For $r\ge5$ all nonzero kernels at **odd** lengths are orthogonal. Use $A=1,B=2,\ldots$ in the files for row lengths. The weight multiplicity is distinct from the kernel dimension per diagram.

| $s$ | Diagram | Identity length | Kernel | Weight multiplicity |
|---:|---|---:|---:|---:|
| 0 | $(2r,3,3)$ | $2r+5$ | 1 | 1 |
| 0 | $(2r-1,4,3)$ | $2r+5$ | 3 | 1 |
| 1 | $(2r-1,3,3)$ | $2r+5$ | 1 | 5 |
| 1 | $(2r-2,4,3)$ | $2r+5$ | 1 | 3 |
| 1 | $(2r-2,3,3,1)$ | $2r+5$ | 1 | 2 |
| 1 | $(2r-2,4,3)$ | $2r+3$ | 1 | 3 |
| 1 | $(2r-2,3,3,1)$ | $2r+3$ | 1 | 2 |
| 2 | $(2r-2,3,3)$ | $2r+3$ | 1 | 3 |
| 2 | $(2r-3,4,3)$ | $2r+3$ | 1 | 1 |
| 2 | $(2r-3,3,3,1)$ | $2r+3$ | 1 | 2 |

The entries at lengths $2r+5,2r+3$ count finite classes at lengths $2r+4,2r+2$ respectively. In the middle they give $1+3+3+1+2=10$ and in the incoming space $3+2=5$. Their first images are proved in [FIRST.md](FIRST.md). The outgoing space itself contains $5+3+2=10$ outside the stable span.

## Reduction in rank

The two input complexes are [eleven orthogonal colours](../so11_window_20261220/RANKS.md) and [eight symplectic colours](../sp4_33_20261221/README.md). For each type use the [rank derivative and its highest projection](../sp_product_family_20261221/DELETION.md#surjectivity-on-identities) on ordinary polarized slots. Delete one whole $\operatorname{Tr}(X^2)$ with its multiplicity and project onto the first row shortened by two. Here $X$ is the first scalar. This surjects on the entire identity cochain space by the path filtration. In the inverse direction on coefficient functionals the top map multiplies by a nonzero quadratic marker for $SO$ or by the variable for the $XX$ path for $Sp$. Extra terms have larger path count and are already included. Pieri forces both removed boxes to have been in the first row. The argument applies to each ordinary diagram, before specializing the dotted labels.

The derivative commutes with $Q_0$. Equal identity cochain dimensions in every length give an isomorphism of identity complexes. If a cycle maps to zero in universal cohomology, its derivative does as well. Thus an injective map into universal cohomology stays injective across such a step. With unequal dimensions the surjection still transports a lower bound on each outgoing rank. No commutation of the derivative with $Q_1$ is used.

For completeness [blocks.py](blocks.py) enumerates every diagram with at most seven slots below the first row, by removing the five strips. At rank six the four numbers of diagrams are $20,37,39,21$, with $40,228,210,46$ weight copies. For $r\ge6$ the first label occurs at least eight times. It fills the left end of the first row and covers all lower columns. Inserting or removing two of these entries away from the lower columns gives a bijection between successive ranks. The type $(8,7)$ at $s=1$ first enters at rank five, so its entire symplectic calculation at that rank is new.

## Why the finite test suffices

Put $Y=2r+c$ in the identity complex. The first possible length is $2r+2$ and $2\le c\le6-s$. For every term of the ordinary Weyl subtraction there are at most seven letters other than $X$. Indeed the first entry of a shifted weight can only increase. Every non-$X$ letter uses a transverse slot. In a shifted weight with at least seven copies of $X$, each such letter takes at most one copy. Further copies are forced to be singleton $X$'s.

Apply the [endpoint character](../sp_product_family_20261221/DELETION.md#why-the-dimensions-stabilize) with $b\le7$ other letters. Before tensoring by endpoint sign, the lost outer shapes have size $2Y$, height at least $2r+2$, even rows for $SO$ and paired equal rows for $Sp$. The inner pure-$X$ shapes have size $2(Y-b)$ with the opposite parity condition. Insert the skew character, average over the two possible endpoint cycles of every letter cycle and over permutations of identical jets with their parity. This counts the full identity space. The [independent prefix construction](prefix.py) uses the transposed endpoint shapes.

The outer shape has at most $b$ singletons in the symplectic case by the horizontal two-strips and none in the orthogonal case. Its rows longer than two number at most $2c-4+b\le15$. The inner height is at least $2r+2-2b$. At most $2b$ inner rows are singletons since in the orthogonal case each needs a new box, and the symplectic inner rows are even. Thus there are at most $2c-4+4b\le36$ inner rows longer than two. At $r\ge36$ both diagrams have rows 39 and 40 of length two. Insertion and deletion of that pair preserve every bound and both parity conditions. The two skew rows are empty and the components above and below them occupy disjoint columns. All skew characters are preserved. [The 2,320 integer comparisons](blocks.py) cover both groups, $2\le c\le6$, $0\le b\le7$ and every step from $8\to9$ through $36\to37$. They compare the multisets of compressed skew diagrams before taking any character. Thus no further change occurs after rank eight.

## Rational ranks on all changing diagrams

The [matrix replay](recompute.py) takes all 95 changing cases, including the new two-row type. Its [record](minors.csv) gives each split rank and every tested increment from adjoining commuting trace coefficients. The latter operation is explained in [REVIEW.md](REVIEW.md). All reported nonzero minors lift over the local rings at 251 and 239. For each length use the identity dimension less the two modular split ranks as an **upper** bound on the dimension of identity cohomology.

1. The only omitted split in a changing diagram is the first one at $s=0$ when its source has the preceding rank's dimension and is already injective. Surjective deletion proves injectivity there. In the exception $(9,5,2)$ at $Sp(5)$ the first source grows from 31 to 33. [four.patch](four.patch) implements all four-excess inputs at this three-row diagram. The first two ranks $33,208$ sum to $241$, the entire intervening multiplicity, with zero composition.
2. Every odd-length upper bound is zero or an entry of the kernel table. For the nonzero bounds affected by a change, the [actual first images](FIRST.md) attain those bounds. They lie outside the stable span on the source side since every stable source has a closed completion. This step needs no rank at a still undetermined even length in that same diagram. In particular the test of the new scalar product uses the independent terminal type $(7,3,2,2)$ at rank five, whose single relation is fixed at the orthogonal input rank.
3. Equality at an odd length forces both adjacent modular ranks to be exact. Every split meets such a length. For an even length stack the split with the symbol rows. Its rank plus the preceding rank equals the whole identity dimension in each of the 190 tests. The symbols vanish on boundaries. Consequently any identity cycle with zero stable image lies in the preceding image. At excess four the first split was already injective. This proves the assertions on the even lengths.

[verify.py](verify.py) checks the entire induction, including the sums at odd lengths and the base kernels. [rank6.csv](rank6.csv) lists all 117 diagrams with every length from the first identity to the terminal space. Lower lengths have zero ideal. For example $(11,4,3)$ at orthogonal length sixteen gives $647-230-401=16$ and augmented rank $417$. Its odd successor gives $609-401-205=3$. The next two types in the same weight, $(11,5,2)$ and $(11,7)$, have $597-197-379=21$ and $30-8-14=8$ with augmented ranks $400$ and $22$.

At the middle spin the orthogonal losses on the two even lengths are $333,106$ at rank five and $336,106$ at every higher rank. The symplectic losses are $334,111$ and $337,111$ respectively. The orthogonal incoming and outgoing ranks subtract $5+10$ after adding ten outside directions. On the symplectic side one outside direction is present. Thus the total subtractions are $333+106+5=334+111-1=444$ and $336+106+5=337+111-1=447$.
