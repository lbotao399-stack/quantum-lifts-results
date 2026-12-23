# One unresolved image among 6,894 target copies

[The 28 choices](../DOTTED_TARGETS.md) · [Signed ranks by length](dotted.txt) · [Full calculation](dotted.py) · [Strip and character checks](strips.py) · [The new singlet](RECTANGLES.md)

In the ordered relative $SU(3)$ complex, the 28 chosen second targets allow **at most one independent incoming perturbative image in total**, including the first differential. The remaining possibility is the negative eleven-letter singlet at level 48. It is the product of the level-42 generator and a quadratic scalar, and it vanishes on the Cartan. Its first and second incoming maps are open.

Use [transposed Taylor rows](../../su_windows_20261220/PROOF.md), with $A=1,B=2,\ldots$. Count multiplicities of the compact tops, without weighting by the dimensions of the flavour and dotted representations. The selection covers both signs of charge conjugation $C$ and every letter count $Y$ on those diagrams. It is a subset of the levels 37 through 48.

| $C$ | Classical copies | Ordinary product minors on the Cartan | With the seven-letter class | Further exclusions | Left |
|---|---:|---:|---:|---:|---:|
| $+1$ | 3,849 | 3,843 | 3,843 | 6 | 0 |
| $-1$ | 3,045 | 3,001 | 3,041 | 3 | 1 |
| Total | 6,894 | 6,844 | 6,884 | 9 | 1 |

## The two Cartan tests

The [finite-colour calculation](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) uses 251 and keeps every row. Of the 946 signed lengths, 171 have positive difference between cochains and the two incident split ranks. At every length this difference bounds the classical cohomology dimension from above by reduction of minors.

On Cartan-valued letters, conjugation contributes $(-1)^Y$. Use the [Weyl group action](../../frontier_20261220/cartan.py) of the three-colour theory. Start with scalar traces of degrees two and three and recursively take [translations and scalar multiplication](../../frontier_20261220/generated.cpp). Keep independent columns on each diagram. These operations preserve classical closure and commute with restriction. Every retained minor gives a rational lower bound on the restriction rank, since a common extension of the coefficient field can be used for the Weyl basis. This accounts for 6,844 copies.

At BBBBB with seven letters the Cartan cochain space has Weyl character $4,0,1$ on the identity, a transposition and a three-cycle. Hence the invariant dimension is $(4+3\cdot0+2\cdot1)/6=1$. The [signed cycle](RECTANGLES.md#a-direct-detector-on-the-cartan) restricts nontrivially, with first pairing $109$ modulo 251. Insert this one-dimensional space at this single step and repeat the same operations. Rescaling its generator by a unit leaves every image unchanged. The new lower bound is $6\,884=6\,844+40$.

These lower bounds concern commuting restrictions. The [Cartan image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) rules out every incoming perturbative differential in a space where this lower bound reaches the signed upper bound. It applies also to the residual of a corrected representative, modulo the preceding images.

## Nine more exclusions

The following are all rows at nine letters where the enlarged minor is smaller than the upper bound. The arrow records the two counts in this order. The last column gives the scalar of [lowering followed by translation](ADJOINT.md#positive-sign) on the indicated strip. A dash denotes the initial class.

| $C$ | Starting class | Destination | Minor to bound | Scalar |
|---|---|---|---:|---:|
| $+$ | BBBBBBB | BBBBBBBA | 0 to 1 | 21 |
| $+$ | BBBBBBB | BBBBBBBAA | 0 to 1 | 44 |
| $+$ | BBBBBBB | BBBBBBBAAA | 0 to 1 | 69 |
| $+$ | BBBBBBB | CBBBBBB | 0 to 1 | 12 |
| $+$ | BBBBBBB | CBBBBBBA | 0 to 1 | 34 |
| $+$ | BBBBBBB | CCBBBBB | 0 to 1 | 26 |
| $-$ | BBBBBBBB | BBBBBBBB | 0 to 1 | — |
| $-$ | BBBBBBBB | BBBBBBBBA | 1 to 2 | 24 |
| $-$ | BBBBBBBB | BBBBBBBBAA | 2 to 3 | 50 |

For the positive sign start from the [level-36 singlet](../../su_quantum_20261221/singlet/README.md). A divided product supplies this class. It survives, and its only one-box parent has zero cohomology at nine letters. The [vertical-strip injection](../../su_windows_20261220/PROOF.md#taylor-lowering) thus supplies one copy in each listed diagram. For each, the iterated lowerings have a component returning a nonzero multiple of the original singlet. Translations and lowerings act on every page by the [ordered identities](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels). If such a translated class were hit, the lower singlet would be hit on the same page.

For the negative sign take the [level-42 singlet](RECTANGLES.md). The space generated from scalar traces and the seven-letter class is preserved by lowering. This follows from graded Leibniz, the translation anticommutator and the vanishing of the seven-letter parent BBBBA. At BBBBBBBB with nine letters the generated space vanishes over the rationals by the [two parent tests](RECTANGLES.md#signed-ranks-and-last-operations). Hence its restrictions lower to zero there. The new singlet restricts nontrivially, and lowering its two translates gives the original nonzero restriction. This proves independence from the enlarged minors over the rationals. All three negative rows have injective restriction.

## The remaining singlet

At BBBBBBBBB with eleven letters the only nonempty sign is negative. The [product minor](RECTANGLES.md#two-products) and the signed bounds give
$$
26\,982-18\,612-8\,369=1,\qquad
18\,613-18\,612=1 .
$$

The entire Cartan cochain space vanishes here, even before taking Weyl invariants. Indeed eighteen Taylor slots on eleven letters require at least four singletons. The singleton colour space has dimension two, so the singleton diagram has at most two rows. Its width is at most two by containment in the rectangle. This forces four singletons and seven size-two blocks. In the transposed convention the size-two blocks are odd. With two Cartan colours, at least four have the same colour, giving the fourth exterior power of the space of alternating slot pairs. Antisymmetrize within each pair and across the four pairs. The [character calculation](strips.py) gives exactly DAAAA and CBBA, each once. Their widths exceed two. Adding the other blocks cannot restore containment. The independent full Weyl character calculation gives $0,0,0$.

The [shift rule](../../su3_window_20261221/level36/PARTNERS.md#all-incident-pairs) therefore leaves the following tests for a nonzero second image here. First quotient the target by the first differential from CCCBBBBB at **eleven** letters. For a second-order source in DDDBBBB at **twelve** letters solve the first equation in CCCBBBBB at **eleven** letters, whose split lands at twelve. The first incoming map to that source and every homogeneous correction must be retained. The vanishing of the Cartan space alone gives no positive lift.

## Replay

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) with assertions enabled. The source for the extra diagonal seed is fixed in revision c0fbdbc2351ce3baefe583453a89e58b7e32f27e.

~~~sh
cd algorithms/su_obstructions_20261223/transfer
python3 -Bu rectangles.py
python3 -Bu dotted.py
python3 -Bu strips.py
~~~

The signed table has columns for the diagram, sign, length, cochain dimension, incoming and outgoing split ranks, classical multiplicity and the two Cartan lower bounds. The complete replay checked all 946 entries. Both the full-row calculation and the independent strip and character checks exited with status zero. The SHA-256 of the table is `0199722dba325f12b1d4dd0347173fffde2a6c36a2103dd3ee62cb1ce70d39e7`.
