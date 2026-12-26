# Lifting the transpose of the first action

[Line calculation](README.md) · [Colour and Taylor tensors](../../../so9_sp4_marked_20261221/COLOUR.md) · [Integral polarizations](polarizations.json) · [Two-pair test](TRACE.md)

This calculation concerns the single arrow from $FECB_{14}$ to $EDBBB_{14}$. We only need the transpose on scalars and on one exterior pair. The following formulas use the [sign twist on endpoints](../../../so9_sp4_marked_20261221/COLOUR.md#the-two-colour-operations). Before transposing the Taylor operation each letter has two antisymmetrized ends and edges are symmetric.

## The lifted colour operation

For the two selected ends $u,v$ begin with the transposition $(u,v)$. If these ends are joined by an ordinary edge, add
$$
8-\sum_{\substack{k\ne u,v\\\text{endpoints}}}(u,k)
 -\sum_{\substack{k\\\text{open ends}}}(v,k).
$$
Sum over both ends of each of the two letters. [words.py](words.py) keeps the list of edges and the ordered odd factors. A reversed letter has sign minus.

On scalars the action intertwines the restriction $[t^5]P(e+t xx^{\mathsf T})$, where $e$ lists the ordinary edges and $x$ denotes an even open end. On a retained edge the transpose of exchange minus contraction is the first transposition and the first two terms in the display. If the selected edge is marked, exchanges with the eight other marked ends cancel the dimension term. For an unmarked spectator edge the two ways of exchanging one of its ends with $u$ give exactly the extra two exchanges with $v$ when the spectator is marked instead. This proves the formula on restricted diagrams, including those on which the interaction splits a circle.

The operation commutes with $U$, since it only permutes ends with their labels. Commute the even colour part past a cut on an input with ten open even ends. The new exchanges with the two opened ends of a spectator edge cancel the two ways of cutting the exchanged edge. With $M_{uv}=x_u\beta_v+\beta_u x_v$, the remaining commutator on a retained edge, with remaining diagram $f$, is
$$
(8-10)M_{uv} f-2x_u x_v Uf=-2U(x_u x_v f).
$$
Indeed each old open end contributes $M_{uv}$ times its old value and twice $x_u x_v$ times its odd substitution. Thus including the odd Taylor operation gives anticommutation with the cut in the quotient, in the degree used here.

## Taylor slots and the overlap

Write $q$ for this lift of the transposed $Q_1$. On the highest vector select the two copies of slot 5, denoted by $s$, and replace them with the determinant on $a,b,c$, the first three slots. This reads the unique horizontal and vertical strips through $EDBB$. The term on the two bottom entries and the top three rows has nonzero coefficient. On two singles take the three signed choices of $a\mid b\wedge c$ and both sites for the single. On $s\mid s\wedge h$, where $h$ is an old spectator slot, the word coefficients are as follows. A bar separates the two letter sites. The exchanged column is written in the same site order, with the two packets interchanged.

| Direct packets | Direct | Exchanged |
|---|---:|---:|
| $a\mid b\wedge c\wedge h$ | $2/3$ | $1/3$ |
| $h\mid a\wedge b\wedge c$ | $1/3$ | $2/3$ |
| $a\wedge h\mid b\wedge c$ | $-1/3$ | $2/3$ |

Use the three choices in the first and last rows only. The middle row already contains the determinant. These are the [ordered moments](../../../so9_sp4_marked_20261221/COLOUR.md#taylor-factors) read backwards in exterior words. For a surplus in the triple the alternating inclusion selects one of three positions, giving $(2,1)/3$. A surplus in the single uses $(1,2)/3$ directly. In the last row the selected block and selected slot give $1/4$ on $(-4/3,-8/3)$. Exchanging two odd packets supplies the other minus sign. A spectator exterior pair is passed with the ordinary odd sign. The join on adjacent packets $A,B$ takes $(-1)^{|A|-1} A\wedge B$ for $|A|$ slots in $A$, with the sign through all earlier odd factors. The last-first join on a circle first rotates the last packet to the front.

The lift obeys a corrected identity on scalar inputs $P$ of type $EDBBB$ in $F_5^0$,
$$
\mu qP+q\mu P=K\delta P .
$$
Here $K$ merges the two selected letters into a single triple. For an ordered pair of these letters order their four ends as $u,v,w,z$, reversing letters with the stated sign. Remove the middle two ends $v,w$ and let the new letter use $u,z$. Use both of the following contributions.

* On $v,w$ remove an odd and an even end with coefficient $+1$ in that order and $-1$ in reverse order.
* When $v,w$ form an edge and $z$ is open, remove that edge. For every other open end $k$ use the same alternating removal at $k,z$ and put an edge at $z,k$.

The odd removal passes earlier odd ends with their graded sign. Both operations kill the image of $U$ on scalar inputs. The implementation is `lift` in [words.py](words.py).

Here is the finite verification of the identity in [overlap.py](overlap.py). Disjoint joins cancel. In fact deletion of an ordinary edge away from the selected letters commutes with the colour operator. An exchange with a deleted endpoint cannot create that edge or leave it present. The Taylor signs for the two orders are opposite. The remaining cases use five nonempty $xx$ paths and any number of circles, each factor of length at least two. A path of length one with equal even ends or a circle of length one vanishes. At total length 15 the sixteen length profiles and $\binom{15}{2}$ site choices exhaust 1,680 tests. Give all other slots distinct names.

After subtracting $K\delta$, separate terms with one old label $h$ in a nonsingle packet. There is at most one such label. Within this group substitute $h=a$. All surviving terms have one triple $a\wedge b\wedge c$ and a single $a$. Rename the single back to $h$. Adding all these renamed terms cancels the terms with no such old label, coefficient by coefficient. Alternation proves the same substitution rule for $b,c$.

Finally the difference from this substitution rule is symmetric in the three input positions of $s,s,h$. The code compares the entire group before substitution, with $h$ given the same fresh name for all three choices, for each of the $\binom{15}{3}$ triples at each profile. Renaming after substitution preserves that symmetry. For the remaining fourth label the sum of these three coefficients vanishes. It is the equation replacing slot 4 by 5 on $P$, which follows from the equal last two rows of the highest weight. This last test is needed even though the interaction inserts just three flavour slots.

## Transferring the cycle

For either [open cycle](README.md#vanishing-on-the-product) $X$, endpoint exactness gives $\delta P=X$ modulo $U$ with $P$ in $F_5^0$, since $TX=0$. Take the highest component of $P$. Then $\mu P$ is a restricted dual identity cocycle and represents $-X$ in the resolution. Acting on this ordinary identity functional and subtracting the boundary $D(qP)$ gives
$$
q\mu P=KX-\mu qP
\quad\Longrightarrow\quad
[q\mu P]=[KX-qX].
$$
There is no crossing on $P$ or $qP$. [bar.py](bar.py) solves $\mu H_0=KX$ separately for each spectator monomial. It includes both orientations of the active open path and verifies the full join. Hence the class on the right is represented by $-(qX+\delta H_0)$.

For a word with one exterior pair use the open bar contraction $H$ from [the trace calculation](TRACE.md#the-open-contraction). In this step only the symmetric projection of $\delta H$ and the crossing $TH$ are needed. For an active circle solve the actual adjacent-join system with its rotation and reversal relations. Every right hand side is attained. Its preimage has an odd number of singles. Its symmetric cut vanishes by cancellation of the two orientations, and its crossing vanishes because a circle opened only with $yy$ must split into even pieces. With $Y=qX+\delta H_0$, remove the join boundary of $HY$. The remaining one-pair part is the symmetric projection $v$ of $\delta HY$. [cycles.py](cycles.py) solves
$$
U(v+\delta z)=0 .
$$
Adding the boundary $Dz$ gives the pure two-pair representative, up to one common sign,
$$
T(HY+z).
$$
In particular the cut correction and the bar term enter this last formula with the **same** sign. The [replay](checks.txt) retains every coefficient of the resulting polynomials for comparison.
