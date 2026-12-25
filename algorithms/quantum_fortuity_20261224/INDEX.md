# How many states does the physical index force?

[Level-18 operators](MATCHING.md) · [Formal census](CENSUS.md) · [Index calculation](twined.py) · [Translation calculation](primary18.py) · [Flavour calculation](index18.py) · [Receipt](receipt.txt)

Consider the weak superconformal branch with the sum-of-cubes superpotential, comparing $SU(4)$ to sufficiently many colours. There is a test of quantum fortuity which needs **no identification of individual states**. Bound the number of BPS operators at four colours from below by a signed index and bound the dimension of the possible ancestor space from above. This gives the following conditional lower bounds on independent BPS **conformal primaries modulo the higher-rank image**, at level $j=2(E+J_L)=18$ and right spin zero.

| Ordered information used for upper bounds | Bosons at $(E,J_L)=(8,1)$, $\mathsf C=-1$ | Fermions at $(17/2,1/2)$, $\mathsf C=+1$ | Together |
|---|---:|---:|---:|
| Tree cohomology alone | 16 | 24 | **40** |
| Also the first differential | 98 | 210 | **308** |
| Also the second differential | 118 | 211 | **329** |

All three rows bound the same physical question under successively stronger inputs. In particular $329-308$ counts the improvement in a bound. The explicit formal [21 second pairings](MATCHING.md) give that improvement. This table gives no individual nonperturbative protection theorem for their finite sources. Products are allowed among conformal primaries, and a conformal primary may be a supersymmetry descendant. The [105 primitive directions](CENSUS.md) use a different quotient in the formal complex.

## Physical inputs

1. Use a unitary radial theory with the indicated charges and a protected symmetry-refined superconformal index along the weak branch. Take charge conjugation $\mathsf C$ to act by transpose on matter letters and negative transpose on the ghost and gauge antifield. Take the flavour rotation $D=\operatorname{diag}(1,\omega,\omega^{-1})$ on the three scalars and its inverse on their trace duals, where $\omega$ is a primitive cube root of unity. Both operations must preserve the supercharge. The rotation satisfies the [instanton measure condition](BIRTH.md#what-a-physical-test-would-measure). The table needs only $\mathsf C$ and $D$.
2. At each of the two ranks take the weak spectral limit in this finite charge window with a nonsingular radial metric. Require the leading charge and adjoint, and the additional induced maps used on the chosen row, to give the indicated ordered constraints on states approaching the bound. Include their action on translations. This is an **upper bound** assumption on physical multiplicities. It allows further pairing. The tree row requires no identification of the physical triangle or higher currents.
3. An extending primary must come from a common comparison through a sufficiently large finite rank at the same charges. Require compatibility with the two symmetries and with translations. In particular the comparison induces a map modulo translations. No uniform weak neighbourhood for infinitely many ranks is required. If a chosen comparison fails to factor through the physical higher-rank space, the subtraction of that space is unavailable.

For the second input, an orthonormal set of states at the bound has limiting independent vectors along a convergent subsequence. The leading charge and adjoint annihilate them. When the first pairs have been eliminated, the same argument applies to the next induced map on the remaining finite-dimensional space. The radial adjoint of a translation annihilates a conformal primary. Thus the leading primary vectors are orthogonal to the translated subspaces counted below. This explains why upper bounds suffice without assuming exact equality of the physical and perturbative spectra. The [physical current discussion for maximally supersymmetric Yang–Mills](PHYSICAL.md) is separate.

## Counting the colour invariants

The following finite sums are independent of the ordered matrices. Let $Y$ be the number of letters and let $\sigma$ be a permutation of the $Y$ positions. On invariant tensors of full $N$-by-$N$ matrices the traces of $\sigma$ alone and of $\sigma$ followed by transpose on all matrices are
$$
 \sum_{\substack{\nu\vdash Y,\ \ell(\nu)\le N\\\text{partitions}}}
 \chi_\nu(\sigma)^2,\qquad
 \sum_{\substack{\nu\vdash Y,\ \ell(\nu)\le N\\\text{partitions}}}
 \chi_\nu(\sigma^2).
$$
Here $\ell(\nu)$ is the number of rows and $\chi_\nu$ the symmetric-group character. Schur–Weyl decomposition gives one endomorphism space of the corresponding permutation representation per allowed partition. The permutation acts on both factors. Transpose exchanges them, giving the trace of the square in a real orthogonal basis. To pass to traceless matrices decompose each full matrix into its traceless part and a scalar. Only unions of complete cycles can carry scalars in the trace. Subtract all nonempty choices recursively on the remaining cycles.

For a cycle of length $k$, evaluate the signed letter character with all fugacities raised to $k$ and the symmetry raised to its $k$th power. The graded permutation sign of an odd cycle of letters times the index sign is $(-1)^{k-1}(-1)^k=-1$. The levels of scalar, dual fermion, gauge antifield and ghost are $2,4,6,0$. Each dotted derivative adds three and the undifferentiated ghost is omitted. When transpose is inserted include $(-1)^k$ on the gauge antifield and ghost. For a cycle partition $\lambda$ with $m_k$ cycles of length $k$ the permutation average gives weight
$$
 \frac{1}{z_\lambda},\qquad
 z_\lambda=\prod_{\substack{k\ge1\\\text{cycle lengths}}}k^{m_k}m_k! .
$$
Use $(1\pm\mathsf C)/2$ to resolve the two signs and subtract the next magnetic multiplicity from the desired one to count an irreducible right spin once. [The program](twined.py) computes the characters by multiplication of alternants by power sums and checks their column orthogonality. The same count at each letter number, dotted degree and phase verifies the [trace-relation ranks](CENSUS.md#trace-identities-and-spin) at four and at stable colour dimension.

## Removing spacetime translations

Let $I(j,J_R)$ be the signed multiplicity of right spin $J_R$ at level $j$, in a fixed symmetry sector. The two bound-preserving translations have level three and form a right doublet. With a level variable $t$ and a right magnetic variable $y$ counting twice the weight, the inverse descendant character is
$$
 (1-t^3y)(1-t^3y^{-1})=1-t^3(y+y^{-1})+t^6 .
$$
Consequently the signed multiplicity of conformal primaries at $(18,0)$ is
$$
 I(18,0)-I(15,1/2)+I(12,0).
$$
The add-back is necessary because translations commute.

For this subtraction the bound-preserving translations must act freely on each nontrivial primary module under consideration. Here is the relevant weak-sector check. A conformal primary contributing a state at the bound contributes its highest left weight. The other two translations strictly increase the gap. In an interacting unitary four-dimensional conformal module a conserved-current null at the unitarity bound with both spins positive lowers the left spin by $1/2$ while raising the energy by one. It therefore cannot impose a relation at the highest left weight. Free massless modules could require extra care. At the weak limit each letter has energy minus the two highest spins at least one, and a gauge singlet uses at least two letters. Thus the one-unit massless shortening is absent in the specified spectral window. The vacuum correction to the inverse character has levels at most six. Equivalently one may impose freeness in this window as a kinematic condition.

At four colours the permutation count gives the following integers. Charged combines the two nontrivial $D$ eigenvalues.

| $\mathsf C$ | $D$ sector | $I(18,0)$ | $I(15,1/2)$ | $I(12,0)$ | Primary index |
|---|---|---:|---:|---:|---:|
| $-$ | Neutral | 134 | $-47$ | $-21$ | 160 |
| $-$ | Charged | 258 | $-96$ | $-48$ | 306 |
| $+$ | Neutral | $-112$ | 87 | 41 | $-158$ |
| $+$ | Charged | $-240$ | 174 | 72 | $-342$ |

Before removing translations the total signed count is only $392-352=40$. Afterwards the two signs give **466** and **$-500$**. Combining them too early loses the information needed for the lower bounds.

## Isolating the energy

In the [row grading](CENSUS.md#the-ordered-matrix) the grade $g=Y+p$ gives $2J_L=9-g$, $E=9-J_L$. Grades five, seven and nine are bosonic. The other two displayed grades are fermionic. All grades below five have zero tree cohomology. Here are the exact dimensions with translations retained. Each entry lists grades **five through nine in order**. $U$ is the universal complex specialized at colour parameter four and $F$ the evaluated one.

| Sign and complex | Tree | After $d_1$ | After $d_2$ |
|---|---|---|---|
| $-,U$ | $0,57,259,686,343$ | $0,57,186,578,308$ | $0,57,166,558,308$ |
| $-,F$ | $0,57,707,472,214$ | $0,57,547,291,193$ | $0,57,547,291,193$ |
| $+,U$ | $1,32,263,489,849$ | $1,31,248,283,657$ | $1,31,247,282,657$ |
| $+,F$ | $1,63,300,965,375$ | $1,57,250,643,97$ | $1,57,250,643,97$ |

[The verifier](primary18.py) computes the tree ranks row by row. On two successive rows, subtracting the two diagonal ranks from the block rank gives the induced first rank. The further increment is exhausted by the [grade-seven second pairs](MATCHING.md). Grade five has only a possible row-one source, with no grade-six cohomology in row three. Grade six uses the [direct term](CENSUS.md#the-ordered-matrix). Grade eight has zero increment beyond the tree and first ranks. Grade nine has no outgoing row. Each signed sum is compared, character by character, to the independent colour calculation.

For negative charge conjugation the only other possible bosons are in grade nine. For positive charge conjugation the only other possible fermions are in grade six. Subtract their **upper** bounds from the corresponding absolute primary indices. Opposite-statistics states can only increase the required multiplicity.

## Bounds on primary spaces

To remove translations project the derivative of every closed parent at dotted counts $(p,p-1)$ to the singlet at $(p,p)$. At tree level remove incoming boundaries and identities. At the next step remove the induced incoming images as well, and use only translations lying in the surviving kernel. The columns subtracted by [the calculation](primary18.py) are

| Sign, space and grade | Tree | Through $d_1$ | Through $d_2$ |
|---|---:|---:|---:|
| $-,F$, nine | 0 | 0 | 0 |
| $-,U$, seven | 23 | 11 | 11 |
| $+,F$, six | 20 | 20 | 20 |
| $+,U$, eight | 31 | 30 | 30 |

The grade-nine left spin is zero. For finite grade six the first outgoing rank on all dotted rows vanishes. For universal grade seven the displayed translated classes after the first test have no available second target. In the [colour-weighted bases](CENSUS.md#why-specializing-the-colour-works) the derivative at a fixed pair of rows changes only by a common factor and the split is constant. The first obstruction to a given translated class is affine in $N^{-2}$ modulo that split. Its vanishing at four and five proves vanishing identically. The 11 translations are independent modulo the incoming tree boundaries, whose rank is constant. The grade-seven upper bound can ignore any further incoming pairing.

For universal grade eight every parent used on a dotted row has only scalars and first ghost jets. Their translations have zero triangle. In this case the dimension to subtract is the joint rank of incoming columns and translations. Of 31 translation directions one is already in the first image. The additional second image lands in row two, where all translations are already boundaries or first images. Thus it removes one more dimension. The universal ranks used as lower bounds on constraint ranks at large $N$ follow from nonzero minors at the specialized parameter four. Tree ranks are constant. For first ranks one may use the adjacent block minors, and for the second increment the complete matrix through row two. The same argument applies with the translated columns adjoined. At sufficiently many colours the word spaces have no finite identities in this window.

The resulting primary ceilings and their subtraction are

| Constraints | Four-colour grade nine, $-$ | Large grade seven, $-$ | Four-colour grade six, $+$ | Large grade eight, $+$ |
|---|---:|---:|---:|---:|
| Tree | 214 | $259-23=236$ | $63-20=43$ | $489-31=458$ |
| Through $d_1$ | 193 | $186-11=175$ | $57-20=37$ | $283-30=253$ |
| Through $d_2$ | 193 | $166-11=155$ | $57-20=37$ | $282-30=252$ |

For example, through the second constraint,
$$
 \begin{aligned}
 \text{negative-sign bosons outside}&\ \ge\ 466-193-155=118,\\
 \text{positive-sign fermions outside}&\ \ge\ 500-37-252=211 .
 \end{aligned}
$$
The primary counts at four colours alone are at least $273$ and $463$ respectively. For the tree-only positive-sign calculation the combined difference is negative. Apply the bound separately to the two sectors, keeping only positive contributions.

| Sign and $D$ sector | Tree gap | Through $d_1$ | Through $d_2$ |
|---|---:|---:|---:|
| Negative neutral | 4 | 32 | 40 |
| Negative charged | 12 | 66 | 78 |
| Positive neutral | $-25$ | 60 | 61 |
| Positive charged | 24 | 150 | 150 |

In particular the 24 follows from $342-6(6-2)-6(52-3)=24$. This is why a nonzero tree-only bound is possible in both statistics. No nonzero instanton matrix element has been assumed.

## A check retaining all translations

There is also a smaller bound which avoids removing derivatives. In negative charge conjugation $392-193=199$ bosons are required in grade seven. The large-colour bounds 186 and 166 already give 13 and 33 outside. If the flavour permutations are also exact in the comparison the first bound increases to 16.

To see the refinement, let the cyclic permutation and $D$ act on the scalar triplet. They commute modulo the common cube root, which acts trivially at level 18 since the total scalar slot number is divisible by three. They give a group $\mathbb Z_3^2$ on this space. A transposition exchanges the last two flavours and inverts both generators. The resulting group of order 18 has the trivial and sign representations and four doublets obtained by pairing nontrivial characters with their inverses. All eight nonidentity rotations have the same triplet eigenvalues $1,\omega,\omega^2$ up to a common cube root. All reflections are conjugate.

For $\mathsf C=-1$ the signed traces on identity, a nonidentity rotation and a reflection are $392,5,-10$. The rotation value also follows from $134-129=5$. The two-dimensional character pairs each have multiplicity $(392-5)/9=43$. The rotation-invariant signed count is $(392+8\cdot5)/9=48$, which splits as $19+29$ by the reflection. [The calculation](index18.py) restricts the neutral word spaces to symmetric and alternating flavour sums. For a nonzero $D$ charge the cyclic permutation permutes three distinct perturbative phase spaces, giving equal multiplicities for its three eigenvalues.

| Multiplicity | Signed index | Grade nine at four | Grade seven at large colour through $d_1$ | Through $d_2$ |
|---|---:|---:|---:|---:|
| Trivial | 19 | 1 | 21 | 17 |
| Sign | 29 | 24 | 5 | 5 |
| Each of four doublets | 43 | 21 | 20 | 18 |

Taking positive parts gives $8(43-21-20)=16$ and $(19-1-17)+8(43-21-18)=33$. These count classes with translations allowed in the comparison, using weaker kinematic input. They are alternative bounds on a different quotient and must not be added to the primary counts.
