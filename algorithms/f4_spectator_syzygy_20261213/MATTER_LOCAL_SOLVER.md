# Exact local inhomogeneous matter solver for the full F4 third extension

This is a constructive step toward the original augmented third-order
membership test. It supplies an explicit exact right inverse for the
entire local matter contraction, including its entire cokernel, with
no symmetry-selection operator. It also identifies the inhomogeneous
compatibility on the complete *unstraightened* spectator presentation.
It does not yet solve the full column transfer and differentiated-scalar
equations. The canonical score remains 76/100.

## Native maps and exact coefficients

Use the original trace metric B and exterior convention in
[the preceding tensor calculation](../f4_seventh_extension_20261212/TENSORS.md).
Write g for the 52-dimensional colour algebra. In this note K is the
matter restriction on the marked scalar triple and J is the ordinary
bracket on the ordered pair:
\[
\begin{aligned}
K(x\wedge y\wedge z)&=[x,y]\otimes z-[x,z]\otimes y+[y,z]\otimes x,\\
J(x\otimes y)&=[x,y].
\end{aligned}
\]
The two unmarked triples and both dotted ghost factors are left intact.
The superscript * below denotes the **native metric transpose**, not an
adjoint in a newly chosen physical inner product. Thus
\[
K^*(a\otimes b)=\delta(a)\wedge b,
\qquad
\langle \delta(a),x\wedge y\rangle=B(a,[x,y]).
\]
This is precisely the old matter-split convention. The native flavour
contraction is kept in the definition of the pulled-back right-hand side;
no normalization of the one-loop operation is inferred from the local
colour calculation.

The first identity is the complete Jacobi relation JK=0. Put
\(X=4KK^*\), which is integral because the entries of \(2B^{-1}\)
are integers. With the native adjoint Casimir 18 and with
\(C_{\mathfrak g\otimes\mathfrak g}\) denoting the simultaneous
quadratic colour Casimir on the **entire** ordered pair, the following
identity is verified coefficientwise:
\[
X=2(C_{\mathfrak g\otimes\mathfrak g}-54I)-4J^*J.
\]
Indeed the right side in an ordered pair basis is
\(-36I+4\sum_{i,j}B^{ij}\operatorname{ad}(e_i)\otimes
\operatorname{ad}(e_j)-4J^*J\).
The check also gives \(4JJ^*=-72I\). No diagonal colour normalization
or non-native Gram matrix is used.

## Complete local solvability and explicit solution

Exact integer elimination on the **full** 52 by 2704 bracket matrix
gives 52 independent pivot columns. Its 2652 free-coordinate kernel
columns are reconstructed over the rationals; clearing denominators
requires at most a factor of two. On every one of these 2652 columns,
the native matrix X satisfies
\[
\big(X^4+228X^3+17552X^2+552384X+6096384I\big)R=0 .
\]
The polynomial is \((X+108I)(X+56I)(X+36I)(X+28I)\).
This is a direct complete kernel-basis check, not an inferred
differential rank or a test on a few sampled pair vectors.

It follows that for **any** ordered-pair tensor R with JR=0 the
following explicit native exterior-cube tensor solves KH=R:
\[
 H=-\frac{4K^*}{6096384}
 \big(X^3+228X^2+17552X+552384I\big)R .
\]
Conversely KH=R implies JR=0 by Jacobi. The checker independently
applies K to the numerator of this formula on every free-coordinate
column and compares with \(-6096384R\). Thus
\(\operatorname{im}K=\ker J\), and every local solution is this
particular H plus an arbitrary element of the **entire** kernel of K.
This kernel has dimension \(22100-2652=19448\), in agreement with the
inherited exterior-cube harmonic theorem. All 22100 native cube words
and all 2704 ordered pair words remain in the formulation.
The inverse is only applied after the condition JR=0 is established;
it is not applied to an arbitrary cochain to select a subspace.

## Why the inhomogeneous local condition follows from the earlier Ward chain

Pull back the true matter source and its old-functional right-hand side
to the complete spanning flavour presentation: two unmarked
determinant triples, the complementary two-flavour matter letter
contracted with one scalar, and the eight original first ghosts.
The full tensor R is the native-metric representative of this
pulled-back functional. It includes every first-order fan term, including
the terms in which the active scalar is in a spectator triple.

The kernel of the local classical *split on sources* is the image of
\(J^*\). Indeed the split is \(K^*\), the native pair metric is
nondegenerate, and \(\operatorname{im}K=\ker J\) was just proved.
The image of \(J^*\) has dimension 52. Its complete local source
predecessor is the third jet with all three scalar flavour slots.
The classical split of this jet is the invariant sum of the
complementary matter/scalar brackets, with the original dual-flavour
signs. Its colour map is a nonzero equivariant copy of the adjoint
inside the pair. It lies in \(\ker K^*\) by the literal classical
nilpotence identity, and hence its image is exactly the 52-dimensional
kernel just proved. The nonzero statement follows from any nonzero
native bracket and the degree-three divided-jet split into degrees
two and one; no quantitative choice of the common split coefficient
is required for this image identity.

Retain every original spectator and first ghost on this predecessor A.
It has length 15 and two excess Taylor slots, with no dotted slot on
the third jet. Its classical image has only the matter-fermion source
type. The old affine functional satisfies
\(\widehat h Q_0=\eta Q_1\), including both homogeneous changes.
The complete support count of [the bracket-spectator syzygy](README.md)
excludes \(Q_2 A\) and \(Q_2Q_0A\) termwise, also for one third jet.
Consequently
\[
\widehat h Q_1Q_0 A
=-\widehat h Q_0Q_1A
=-\eta Q_1^2A
=\eta(Q_0Q_2+Q_2Q_0)A=0.
\]
This shows that the pulled-back inhomogeneous R annihilates every
local source-kernel direction, for every spectator and ghost
coefficient. Equivalently JR=0 in the corresponding complete
ordered-pair tensor. This argument uses the old Ward identity with
its prescribed three scalar values, and is valid for *both* old free
parameters. It does not claim the same identity for arbitrary old
coefficients not satisfying those values.

All pure-ghost bracket relations on the spectator ghost slots are
inherited by R: the one-loop fan on a matter input consumes the matter
letter and a complementary scalar, so it leaves the eight first
ghosts as spectator exterior letters. The old functional annihilates
their pure-ghost bracket ideals. Spin covariance is inherited in
the same way from the old invariant functional. The explicit inverse
acts only on the last scalar triple and commutes with the gauge
action; it preserves these spectator relations and the complete
two-column scalar spectator presentation. This yields an explicit
local particular solution once the actual old-functional coefficients
are assembled. It is not yet an actual nine-scalar flavour-singlet
extension: the third-column straightening still has to be imposed.

## How to integrate the full equations without losing freedom

In the complete first-pair spectator domain, retain all three columns
and all homogeneous solutions of the local equation. Write the
terminal tensor as the above explicit particular solution plus an
unknown tensor in the entire local kernel; the particular solution
depends linearly on the full old affine family, not on one frozen old
column. Impose the **full** compact transfer equation of
[COMPACT_TRANSFER.md](COMPACT_TRANSFER.md) on their sum. Since that
operator preserves the complete first-pair spectator domain, its
zero equation is exactly the remaining native straightening conditions.
Impose the remaining differentiated-scalar equation and verify all
literal matter equations and pure-ghost equations on the resulting
sum. Equivalently, keep the original full 30117 augmented variables
and use the local formula to construct candidate witnesses, checking
them in the original system.

This gives a direct inhomogeneous route that does not require finding
an arbitrary kernel of a rectangular 59,758,400-entry local map, and
does not require generating the enormous expanded transfer files in
order to establish the local compatibility. It is not an observed
end-to-end speedup. No native copy, finite-colour relation, earlier
image or homogeneous coefficient may be discarded.

The full coefficient tensor R from the **actual** five old dual
columns and all first-order fan terms, the cross-type scalar transfer,
the differentiated-scalar equations and the complete final augmented
membership still need numerical assembly/verification. In particular
the local particular solution alone cannot establish third-page
survival or any fourth differential. The compatibility-row rank of
PR23 remains an independent mandatory input. The SU3 level-29 chain
and full through-level-30 second-order window are already completed
on PR22; this contribution deliberately does not repeat them.

## Executed exact independent checks

Run from the repository root:

~~~sh
node algorithms/f4_spectator_syzygy_20261213/matter_local_control.js
~~~

The [receipt](matter-local-control.json) records the actual run on
the pinned native F4 input. The contraction K is constructed directly
from each sorted triple and the three literal brackets. The metric
transpose is reconstructed by raising both colour indices with the
native inverse metric and then wedging the remaining scalar; its
bilinear pairing is independently checked by applying the full
exterior metric. The complete independent two-leg Casimir computation
reproduces the exact matrix KK*. The kernel of J is obtained by
ordinary integer row elimination with all free columns retained; the
inverse check is direct multiplication by K, not a spectral argument.

| Check | Complete logical coefficient count or column count |
|---|---:|
| Native metric inverse | 2704 |
| Jacobi on all sorted triples | 22100 |
| Native metric transpose equality | 59758400 |
| Independent full two-leg Casimir equality | 7311616 |
| Native bracket kernel and exact inhomogeneous inverse | 2652 columns |

Sparse equality includes all zero coefficients. All arithmetic is
exact integer arithmetic with overflow checks; the largest numerator
in the checked particular solutions is 3898368. The local run
independently decoded the pinned compressed input and checked its
length and CRC; the portable Node replay authenticates its SHA-256.

This is an independently cross-checked local algebra result, not an
independent review of the still-open full augmented gate. No ledger
or scoring change is made.
