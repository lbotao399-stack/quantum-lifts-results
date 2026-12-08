# Exact charge support and the inherited Taylor-Ward refinement

The original notation is retained: `N` is the defining dimension of `SO(N)`,
`p` is the power of `S=Tr_N(lambda_plus lambda_minus)`, and `r` is the incoming
spectral-sequence order. Native weights below are dotted-first, as in the
registered source. No operator selecting a Taylor, colour or cohomology
subspace is constructed or applied.

## 1. Charge support, without an extra Ward assumption

The pure target has native weight `(p,p;0,0,0)` and length `2p`. The exact
charge and length shifts of an incoming order `r` force its leading source to
have

\[
(p-r,p-r;r,r,r),\qquad Y=2p+r-1.
\]

Every dotted degree is nonnegative. Therefore

\[
1\le r\le p.
\]

This is an unconditional bound within the pinned relative holomorphic jet
complex. The first source beyond this bound has dotted degree `-1` and is
absent; every later one has a still more negative degree.

| Target | Charge-only incoming orders | First charge-forbidden order |
|---|---|---:|
| SO(19), `S^10` | `1,2,3,4,5,6,7,8,9,10` | 11 |
| SO(25), `S^13` | `1,2,3,4,5,6,7,8,9,10,11,12,13` | 14 |
| SO(26), `S^14` | `1,2,3,4,5,6,7,8,9,10,11,12,13,14` | 15 |

The earlier public statement that the first target reaches `E5` and the other
two reach `E6` is an attributed input from
[the pinned discussion](https://github.com/lbotao399-stack/quantum-lifts-results/blob/f211a54107d2d44128538bf445f293837640762a/RESEARCH_DISCUSSION.md#d014--2026-11-22--dot--orthogonal-first-invisible-glueball-conjecture).
It is not a fresh lower-page replay in this packet.

## 2. What the stronger Taylor cutoff assumes

The existing orthogonal source inventory restricts to the Taylor type

\[
(p-r,p-r,\underbrace{3,\ldots,3}_{r\text{ rows}}).
\]

Its underlying full Taylor-Ward selection is stronger than conservation of
the five weights alone. For a polynomial Taylor partition, the first two
highest weights are its first two row lengths. The three scalar highest
weights are the heights of its first three columns minus two, with negative
values replaced by zero. This is the explicit rule implemented in
[the public F4 inventory](https://github.com/lbotao399-stack/quantum-lifts-results/blob/f211a54107d2d44128538bf445f293837640762a/algorithms/f4_complete_source_20261124/character_inventory.py).

If the full incoming map obeys this selected highest-weight rule, then the
required scalar weights `(r,r,r)` force all three columns to have height
`r+2`. The first two rows must have length `p-r`; all the following `r` rows
must have length three. Such a partition exists precisely when

\[
p-r\ge3,\qquad 1\le r\le p-3.
\]

This proves the partition-theoretic refinement under that Ward selection.
The current packet does **not** supply a new all-order proof of the full
Taylor-Ward identity. In particular, the source driver's use of
`range(1,min(power-3,through)+1)` is not by itself such a proof. The three
charge-allowed orders above `p-3` remain conditional exclusions here.

| Target | Orders under the selected Taylor-Ward rule | First excluded diagram |
|---|---|---|
| SO(19), `S^10` | `1,2,3,4,5,6,7` | `(2,2,3,3,3,3,3,3,3,3)` at order 8 |
| SO(25), `S^13` | `1,2,3,4,5,6,7,8,9,10` | `(2,2,3,3,3,3,3,3,3,3,3,3,3)` at order 11 |
| SO(26), `S^14` | `1,2,3,4,5,6,7,8,9,10,11` | `(2,2,3,3,3,3,3,3,3,3,3,3,3,3)` at order 12 |

The displayed excluded tuples fail the nonincreasing row condition. Sorting
their entries would change their first two highest weights, and therefore
would not repair the required source type.

The exact remaining sources under this refinement, after the attributed
lower-page survival, are:

| Target | Order | Native leading-source weight | Length |
|---|---:|---|---:|
| SO(19), `S^10` | 5 | `(5,5;5,5,5)` | 24 |
| SO(19), `S^10` | 6 | `(4,4;6,6,6)` | 25 |
| SO(19), `S^10` | 7 | `(3,3;7,7,7)` | 26 |
| SO(25), `S^13` | 6 | `(7,7;6,6,6)` | 31 |
| SO(25), `S^13` | 7 | `(6,6;7,7,7)` | 32 |
| SO(25), `S^13` | 8 | `(5,5;8,8,8)` | 33 |
| SO(25), `S^13` | 9 | `(4,4;9,9,9)` | 34 |
| SO(25), `S^13` | 10 | `(3,3;10,10,10)` | 35 |
| SO(26), `S^14` | 6 | `(8,8;6,6,6)` | 33 |
| SO(26), `S^14` | 7 | `(7,7;7,7,7)` | 34 |
| SO(26), `S^14` | 8 | `(6,6;8,8,8)` | 35 |
| SO(26), `S^14` | 9 | `(5,5;9,9,9)` | 36 |
| SO(26), `S^14` | 10 | `(4,4;10,10,10)` | 37 |
| SO(26), `S^14` | 11 | `(3,3;11,11,11)` | 38 |

No nonzero source cohomology, continuation or incoming differential is inferred
from a row of this table. Without the all-order Ward refinement, the last
three charge-allowed orders of each target must also remain on the inventory.

## 3. The complete chain uses only the two lowest bare operations

This reduction was already stated in
[the uniform third-order proof, Section 5](https://github.com/lbotao399-stack/quantum-lifts-results/blob/f211a54107d2d44128538bf445f293837640762a/algorithms/structural_uniform_20261204/UNIFORM_PROOF.md).
It is applied here to every allowed source and every homogeneous correction,
rather than claimed as a new general theorem.

The coefficient `O_j` in an order-`r` continuation has exactly

\[
(p-r+j,p-r+j;r-j,r-j,r-j),\qquad Y=2p+r-1-j.
\]

The total Taylor degree is `2p+r-j`, so the degree minus the number of letters
is exactly one. In the relative complex every letter has positive Taylor
degree. Consequently each monomial has one second jet and otherwise only
first jets. This conclusion applies to the entire charge space, including
every homogeneous solution of a lower correction equation.

The arity assumption is supplied by the actual pinned kernel, not inferred
only from its degree shift. The all-loop formula `eq-sum-N4`, and its graph
classification `b-00210` and `b-00213`, in
[the pinned manuscript](https://github.com/lbotao399-stack/quantum-lifts-results/blob/f211a54107d2d44128538bf445f293837640762a/nonperturbative-lift/sources/all-loop/main.tex)
give exactly `k+1` functional derivatives and two output fields for the native
bare `Q_k`. Its flavour degree decreases by `k` in each of the three flavours.
Any contributing set of inputs must therefore contain at least `3k` scalar
slots. But `k+1` letters from a jet-excess-one monomial have at most `k+2`
Taylor slots in total. For every integer `k>=2`,

\[
3k-(k+2)=2k-2\ge2,
\qquad Q_kO_j=0.
\]

This argument retains inputs on different trace factors; it does not drop
trace-joining, trace-splitting, or cross-factor contributions. It uses the
complete pinned formal fan operation. It is not an independent microscopic
current/contact calculation and does not establish an additional untwisted
physical comparison.

The entire continuation problem is therefore

\[
Q_0O_0=0,\qquad
Q_0O_j+Q_1O_{j-1}=0\quad(1\le j<r),
\]

with incoming obstruction represented by

\[
Q_1O_{r-1}.
\]

If a final classical primitive exists, its coefficient `O_r` has no scalar
slots; hence `Q_1O_r=0` as well. A fifth or later induced differential can
still be nonzero: iterating the lower correction equations is not the same
operation as applying a bare higher-loop kernel.

## 4. The registered fifth-order source

At `N=19,p=10,r=5`, the original Pfaffian coefficient has degree

\[
p+2r+3=23>19
\]

and first-jet length

\[
2p+r=25.
\]

The native Pfaffian relation is zero at finite colour. Every monomial has at
least one odd-length trace, so the literal odd-trace primitive gives a closed
finite-colour leading source of length 24. The natural primitive is a
degree-lowering homotopy on the odd-trace ideal; it is not an idempotent onto
a selected representation.

Its first image lies in the entire first-jet weight `(6,6;4,4,4)`. The new
complete inventory in this packet has 59169 stable ordered coordinates and
195 predecessor/81 terminal finite-relation singlets, divided into four
nonzero Taylor blocks. The actual classical action on those blocks and the
complete native first image are still uncomputed. No fifth-order obstruction
or final-page conclusion follows from the dimension counts.
