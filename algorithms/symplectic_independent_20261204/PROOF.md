# Exact proof and independent verification boundary

Notation follows the supplied native complex: `Y` is word length; `Q0` is the
classical odd differential; `C^Y` is the universal graded trace space; `I^Y` is
the kernel of finite-colour evaluation; `E,F` are the dotted raising and lowering
operators. `J`, `X_i`, and `A_i=J X_i` are the symplectic form, adjoint matrices,
and symmetric tensors used by the direct construction.

## 1. Tensor zero and every sign

For Sp(N), the defining representation has dimension `2N` and

\[
J^T=-J,\qquad X_i^TJ+JX_i=0,\qquad
(JX_i)^T=-X_i^TJ=JX_i.
\]

Antisymmetrizing `2N+2` fundamental indices gives zero. Expanding that
antisymmetrization as the Pfaffian matching sum and contracting its remaining
indices with the symmetric `A_i` and copies of `J^{-1}` therefore gives an exact
polynomial identity, for arbitrary commuting and anticommuting adjoint entries.

Orient every contraction edge from its lower numbered half-edge to its higher
numbered half-edge. Following a connected cycle alternates a symmetric tensor and
a contraction. Reversing an `A_i` contributes no sign; traversing `J^{-1}` against
its orientation contributes `-1`. The matrix contraction along the cycle is

\[
\operatorname{Tr}(A_{i_1}J^{-1}A_{i_2}J^{-1}\cdots A_{i_k}J^{-1})
=\operatorname{Tr}(JX_{i_1}X_{i_2}\cdots X_{i_k}J^{-1})
=\operatorname{Tr}(X_{i_1}X_{i_2}\cdots X_{i_k}).
\]

Reordering the original tensor coefficients into this cycle order contributes
one further `-1` for each inversion of two odd vertices. The Pfaffian sign is
`(-1)` to the number of crossing chords. Thus the coefficient is precisely the
product of the crossing-chord sign, reversed-contraction-edge sign, and odd-vertex
inversion sign. `verify.py` computes these directly. The production code's
recursive Pfaffian sign and canonicalizer are not imported.

Graded cyclicity moves a block of parity `a` past its complementary block of
parity `b` with sign `(-1)^(ab)`. Reversing a trace of length `k` containing `r`
odd matrices has sign `(-1)^(k+r(r-1)/2)`: the `k` minus signs come from the
symplectic transpose condition, and the remaining sign reverses the odd
coefficients. Odd trace factors anticommute and repeated identical odd trace
factors vanish. The independent canonicalizer implements these exact rules.

Two marked indices on the same symmetric tensor give zero. With one marked leg
on each marked tensor, the complementary graph consists of paths between marked
tensors and cycles of unmarked tensors. In the audited lengths there are zero,
one, or two unmarked tensors. Up to vertex labels, the possibilities are:

| Unmarked tensors | Complementary graph |
|---:|---|
| 0 | Direct paths between marked tensors |
| 1 | One tensor inserted into one path |
| 2 | Both inserted into one path; one inserted into each of two paths; or one separate two-tensor cycle |

A one-tensor closed cycle is zero because `Tr X_i=0`. These are exactly the
implemented patterns. Completeness of the final sampled recipe bank is certified
by the independent dimension and minor checks below; exhaustive sampling is not
assumed.

The general invariant-theory context is the symplectic first and second
fundamental theorems: contractions generate invariants and the Pfaffian relations
generate their kernel. See Lehrer and Zhang, [The Brauer Category and Invariant
Theory](https://arxiv.org/abs/1207.5889), Theorem 4.8, and Rubey and Westbury,
[Combinatorics of Symplectic Invariant Tensors](https://arxiv.org/abs/1504.02586),
Definition 2.10 and Theorem 2.13. Here polynomial vanishing also follows directly
from the displayed finite-dimensional antisymmetrization.

## 2. The complete dotted-spin projection

The native divided Taylor letter with dotted exponents `(a,b)` has raising
coefficient `a+1` and lowering coefficient `b+1`. Both audited sectors have total
dotted degree six and weight zero. Their possible dotted spins are `0,1,2,3`.
On the weight-zero vector of spin `j`, `FE` has eigenvalue `j(j+1)`. Consequently

\[
(2-FE)(6-FE)(12-FE)
=(12-8FE+(FE)^2)(12-FE)
=144-108FE+20(FE)^2-(FE)^3.
\]

This kills spins `1,2,3` and multiplies spin zero by `144`. It therefore retains
the entire spin-zero identity space. `verify.py` applies the expanded polynomial;
the production generator applies the factors sequentially. Their equality is
checked coefficient by coefficient, and the independent raising action vanishes
on every final row. Dividing a relation by its integer gcd only chooses its stored
primitive integer vector and changes no operator or trace normalization.

## 3. Independent finite and stable dimensions

For the ordinary permutation action on tensor powers of the symplectic defining
representation, the invariant character contains each Schur module with even
column lengths once, subject to the `2N` row cutoff. This is Rubey and Westbury,
Lemma 3.3, with their explicitly stated odd-vector sign twist removed; their
Remark 3.4 explains the transposition in their convention. Our fundamental vector
space is ordinary, and odd physical letters are handled separately.

The adjoint is the symmetric square of that fundamental representation. Each
adjoint permutation cycle of length `k` contributes the average of fundamental
cycle types `(k,k)` and `(2k)`. For each repeated letter, averaging over its
permutation group uses the trivial character for an even letter and the sign
character for an odd letter. `characters.py` performs these rational averages
exactly and enumerates every allowed single-flavour Taylor multiplicity pattern.
The spin-zero multiplicity is the weight `(3,3)` multiplicity minus the weight
`(4,2)` multiplicity.

The symmetric-group character evaluator enumerates literal connected skew Young
diagrams with no two-by-two square and uses the rim-strip height sign. It shares
no implementation with the production beta-number procedure. Identity-permutation
dimensions are checked with the hook-length formula; 918 cycle-type checks also
verify the conjugate-partition sign relation.

`README.md` records the resulting six finite/stable dimension pairs. Each
reconstructed relation is already a proven finite-colour zero. A nonzero minor
modulo `1000003` proves rational linear independence. The number of independent
relations equals stable dimension minus finite dimension in every bank, proving
that each bank is the full finite-colour kernel.

## 4. The independent differential and rational rank bounds

The single-flavour superfield differential is

\[
Q_0c=c^2,\qquad Q_0\phi=c\phi-\phi c.
\]

Its squared action expands as

\[
Q_0^2c=c^2c-cc^2=0,
\]

\[
\begin{aligned}
Q_0^2\phi
&=c^2\phi-c(c\phi-\phi c)-(c\phi-\phi c)c-\phi c^2\\
&=c^2\phi-c^2\phi+c\phi c-c\phi c+\phi c^2-\phi c^2=0.
\end{aligned}
\]

The verifier explicitly expands all allowed Taylor splits, excluding the absent
constant ghost. It independently applies the odd derivation through every trace
factor and compares every formal differential row. Each full basis has correct
native charges, zero raising action, the independently computed dimension, and
full modular rank. The free-letter nilpotence check supplies the exact upper
bound on the sum of incoming and outgoing ranks. Modular lower bounds saturate
that upper bound:

\[
\begin{array}{c|c}
\mathrm{Sp}(3),\ Y=9&1672+1198=2870\\
\mathrm{Sp}(4),\ Y=11&6940+4687=11627.
\end{array}
\]

These are therefore characteristic-zero ranks, and the stable middle cohomology
vanishes. Finite evaluation commutes with the differential, so the identity
kernel is a subcomplex.

## 5. Complete finite cohomology and compressed certificates

Because the stable middle cohomology vanishes, sending a finite cocycle to its
universal differential gives the exact isomorphism

\[
H^Y(C/I,Q_0)
=\frac{I^{Y+1}\cap\operatorname{im}Q_0}{Q_0(I^Y)}.
\]

Indeed, every numerator element has a universal preimage. Changing that preimage
by a finite identity changes its differential by `Q0(I^Y)`. If the differential
lies in `Q0(I^Y)`, subtracting that identity leaves a stable cocycle, which is a
stable boundary. This proves injectivity as well as surjectivity, without an
acyclicity assumption in the outgoing degree.

For Sp(3), independently assembled augmented rank `1255` implies

\[
\dim(I^{10}\cap\operatorname{im}Q_0)
\le1198+174-1255=117.
\]

The 117 independent exact identity-coordinate vectors with exact preimages prove
the opposite inequality. The 181 differentiated source identities have modular
rank `116`. An exact dual annihilates every one and pairs to `1` with the selected
defect, so their rational rank is also at most `116`. Hence

\[
\dim H^9=117-116=1.
\]

For a compressed packet, the verifier checks every exact projection equation,
every kernel coordinate vector, and every source-identity image expansion in the
complete target identity basis. The augmented rank bounds the intersection from
above; independent kernel vectors with zero residual bound it from below. The
dual equations bound the homogeneous image from above and prove independence of
the final classes. Thus compression discards no homogeneous freedom. The complete
Sp(3) kernel and chosen cycle also agree exactly with the separately verified
expanded packet.

The Sp(4) check retains all 122 kernel vectors and all 188 source-identity image
vectors in the supplied packet. Its independently checked outgoing pivot minor
has rank 4687, and every residual has exactly zero coordinates on those pivots.
The pivot-coordinate map is therefore injective on the outgoing image, while
the residual span meets that image only in zero. The residual rank is 61, giving

\[
\operatorname{rank}[Q_0\mid I^{12}]=4687+61=4748,
\qquad\dim(I^{12}\cap\operatorname{im}Q_0)=183-61=122.
\]

All 188 source-identity images are checked in the complete target basis. Their
independent modular rank is 121, and the exact separating dual bounds the rational
rank from above by 121. Hence `dim H^11=122-121=1`. The 14487-term cycle has an
independently verified 12378-term differential, and both dual forms pair to one.
Independently, all 67 length-10 identities
have linearly independent images and zero second differential, giving the exact
bound `rank Q0(I^11) <= 188-67 = 121`.

The residual maps are retained in full: in particular, the target stable
cokernel is not set to zero. This proof establishes classical cohomology in the
specified complete native sectors. A primitive-family quotient, full transported
parent sector, descendants, and quantum lifting remain separate questions.
