# Exact spectator-bracket syzygy for the complete F4 third extension

**New result.** In the full third-order system, the differentiated-scalar
rows whose six unmarked scalar spectators are classical bracket images
are implied by the *inhomogeneous* matter equations. This is a literal
row syzygy, not a rank estimate, and holds for every old dual satisfying
the prescribed scalar values, including both homogeneous changes.
No native coordinate, unknown or original equation is deleted. The
remaining coupled solve, including the matter equations themselves,
is open. The canonical score remains 76/100.

This checkpoint is stacked on PR22 at
c710670ed78ee81ff9af89141d6f3846e428b1f1, so that the complete spectator
coordinate plan is available without duplicating the active scalar
construction. PR23 independently supplies the two composed compatibility
rows' ordinary rank. That rank is not used in the following proof.

## Full equation identity

Use exactly the chain and notation of
[the complete dual witness criterion](../f4_matter_extension_20261213/DUAL_WITNESS_ACCEPTANCE.md)
and [the preceding second-page certificate](../f4_seventh_extension_20261212/README.md).
The old functional satisfies
\[
\widehat h Q_0=\eta Q_1.
\]
This identity holds for the prescribed affine family, not for arbitrary
choices of all five old coefficients without the three scalar-value
equations. Both homogeneous variations have zero composition with
\(Q_0\), so all members of the affine family satisfy it.

Let \(A\) be any source predecessor obtained by replacing a spectator
scalar bracket by its matter-fermion primitive and leaving the
differentiated-scalar second jet unchanged. All other jets are first
jets. The original classical graded derivation gives
\[
 Q_0 A=T+M,
\]
where \(T\) is the differentiated-scalar source with the spectator
bracket and \(M\) the matter-fermion source with the differentiated
scalar split; the two terms here include their original Koszul signs.
This construction is linear in all native colour and flavour
coefficients, including the complete unmarked shape (2,2,2).
The argument works before identifying the singlet contractions and
therefore for their full span. No symmetry-selection operator is
applied.

At degree 17, \(A\) has length 15, with two excess Taylor slots. A
bare \(Q_j\) consumes \(j+1\) inputs and needs \(3j\) flavour slots.
On any length-15 predecessor there are at most \(j+3\) flavour slots
among those inputs, and on \(Q_0 A\) at most \(j+2\). For every
\(j\ge2\),
\[
 3j-(j+3)=2j-3\ge1,\qquad
 3j-(j+2)=2j-2\ge2.
\]
Thus in particular \(Q_2 A=Q_2 Q_0 A=0\). The count also covers a
general predecessor containing a third jet rather than two second
jets. The particular term \(T\) contains only a differentiated scalar
and first jets, and hence \(Q_1T=0\): its two input letters carry
at most two flavour slots, not three.

Using the order-one and order-two nilpotence identities of the pinned
supercharge, without assuming any higher induced differential vanishes,
\[
\begin{aligned}
\widehat h Q_1M
 &=\widehat h Q_1Q_0A-\widehat h Q_1T\\
 &=-\widehat h Q_0Q_1 A\\
 &=-\eta Q_1^2 A\\
 &=\eta(Q_0Q_2+Q_2Q_0)A=0.
\end{aligned}
\]
All compositions have the native charge and length of the corresponding
earlier Ward identity: \(Q_1 A\) has precisely one excess Taylor
slot in the preceding correction sector. This proof needs no choice
of the homogeneous coefficients.

Now let \(H\) be any trial terminal functional on the full 30112
coordinates, satisfying the full matter equation
\(H Q_0 M=\widehat h Q_1 M\) on every matter input. The *literal*
classical identity \(Q_0^2 A=0\) yields
\[
 H Q_0T=-H Q_0M=-\widehat h Q_1M=0.
\]
Consequently the bracket-spectator rows of the differentiated-scalar
equation are consequences of already required matter equations. One
can use the displayed two-term relation as a row-generation rule,
with \(A,T,M\) retaining all native slots and signs. This does not
assume that a solution of the matter equations exists. It does not
give a rank for the remaining augmented system.

There is another exact row relation: summing the derivative mark
over all nine first scalar positions gives the simultaneous adjoint
action on the scalar tensor. Gauge invariance transfers that action
to the eight first ghost slots, whose equal- and mixed-dot bracket
images are already annihilated. This is the nine-scalar version of
the earlier six-scalar total-derivative identity. Its overlap with
the bracket-spectator rows is not counted separately here.

## Complete row-family accounting, not a differential rank

The two unmarked triples span the full six-scalar shape (2,2,2).
The old complete scalar-bracket calculation establishes its image
character in characteristic zero; see the [six-scalar proof at the
immutable input](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/focused_powers/seventh_ward.md)
and the [old exact quotient receipt](../f4_seventh_extension_20261212/receipt.json).
The image dimension is \(40848456+149747=40998203\).
Its quotient character has 35 types. This quotient is used here only
to *count the row families* not covered by the preceding syzygy.
No cochain is replaced with a quotient representative or selected
symmetry component.

| Unmarked spectator family | Dimension | Multiplicity copies | Types |
|---|---:|---:|---:|
| Complete | 129428650 | 202 | 53 |
| Bracket image (rows covered by the syzygy) | 40998203 | 160 | 40 |
| Remaining row families modulo that image | 88430447 | 42 | 35 |

The saved [global output plan](../f4_matter_extension_20261213/review_global_plan.json)
uses the highest-tensor coordinate capacity
\[
 \sum_\lambda m_\lambda
 \dim(\mathfrak f_4\otimes\Lambda^2\mathfrak f_4)_{\mu-\lambda}.
\]
The same formula with the exact six-scalar image and quotient
multiplicities counts the row families covered and not covered by the
syzygy. Here the subscript denotes an ordinary weight space, not a
restriction of the native unknowns. The calculation retains every
one of the 190 output labels. On the 97 outputs with nonzero
exterior-four ghost weight space, the capacities are:

| Capacity (not actual nonzero rows or rank) | Complete | Not covered by this syzygy |
|---|---:|---:|
| Scalar marked coordinates | 2228964 | 534955 |
| Scalar coordinate times exterior-four weight dimension | 1280645878 | 217244916 |

The other 1694009 scalar coordinate capacities in those 97 outputs
belong to the bracket-image row families. For the existing output
(1,0,0,6), the exact count is 2414 = 881 + 1533, with ghost
weight-space dimension one. This does not replace the 1117 original
unknowns or the 592 homogeneous ghost directions of that output.
The capacities are upper counts from the complete character plan,
not measured cost, independent equations, rank, or a claimed actual
speedup. In particular the full row proof also needs the actual
matter equations and their coefficients.

For use in a solver, retain the original 30117 unknowns (or the
equivalent 30114 after the exact three prescribed scalar values)
and all native equation definitions. Construct the matter equations
first, then generate differentiated-scalar row dependencies by the
displayed predecessor identity. Any proposed complete witness must
still pass the entire literal residual, including spectator brackets,
all cross-type cancellations and both old homogeneous freedoms.
The scalar quotient character alone does not identify the concrete
bracket image inside repeated irreducible copies; no arbitrary
copy deletion is justified. This checkpoint supplies the syzygy
and the complete capacity accounting, not such a native basis change.

## Reproduction and independent checks

From the root of this stacked branch:
~~~sh
node algorithms/f4_spectator_syzygy_20261213/check.js
~~~

The calculation was executed before publication in JavaScript with
exact integer arithmetic (BigInt in every Weyl dimension product).
It builds the F4 root system in doubled Euclidean coordinates, then
independently constructs the two root orbits by simple reflections.
Every adjoint weight, including the four distinct zero weights,
agrees. Explicit ordered-index enumeration of exterior degree two
and four agrees with a separate exterior generating-function
recurrence, entry by entry. The full six-scalar character is
recomputed by convolution and signed Weyl reflection and agrees with
all 53 inherited types and 202 copies. The exact Weyl dimensions
reproduce both the complete and prior quotient dimensions; all 190
output capacities and ghost weight spaces agree with the independent
native input plan. The complete row-by-row output and all support
checks are in [receipt.json](receipt.json).

The prior scalar-bracket image character and pinned nilpotence
identities are inherited scientific inputs, not newly reconstructed
native ranks. The support audit separately enumerates every
distribution of at most two excess Taylor slots among all kernel
inputs for orders two through four. The proof above uses the full
literal derivation, not a numerical rank argument. The script and
receipt were fetched back byte-for-byte after publication. This
checkpoint does not claim a fresh GitHub Actions replay or an
independent human review. It changes no scoring gate, resource
budget, or ledger entry. The SU3 level-29 chain and the entire
through-level-30 second-order window are already settled on the
coordinated PR22 branch, so no duplicate SU3 calculation is made.
