# Second-order reverse Taylor identity and the three-colour degree-twelve kernel

The two previously unresolved second differentials into the three-colour
length-nine Taylor diagram $(3,3,3,3)$ have rank zero. All 64 components of
this known classical class survive every formal perturbative page. The
additional certified dimensions are six at level 29 and one at level 30:

$$
8596746+6+1=8596753.
$$

This is a lower bound on the full three-colour region through level 30. Other
degree-twelve diagrams still have unresolved classical or perturbative data.
In particular this calculation does not assert that every second differential
in that region vanishes. The positive-only gate F-E05 and the complete census
gates receive no point from this result.

## Exact operator identity

Use the repository's relative Taylor coefficients, traceless defining-matrix
metric, $Q_0,Q_1,Q_2$, and the existing reverse Taylor operation
$\bar P_0$ and its two-input correction $\bar P_1$. For the recorded shear,
$\bar P_0$ lowers the first dotted degree and adds the second scalar flavour.
The inherited first-order certificate gives, on gauge-invariant polynomials,

$$
\{Q_0,\bar P_0\}=0,
\qquad
\{Q_1,\bar P_0\}+\{Q_0,\bar P_1\}=0.
$$

In unrestricted colour coordinates the second identity includes a term whose
rightmost operation is simultaneous infinitesimal gauge rotation. That term
vanishes on every source and correction used here. The pinned first-order
replay covers 9,674,274 rational equations on all 64 ordered colour pairs
through nine Taylor slots. [Coefficient packet](../su_full_jet_census_20261206/data/reverse-ward-nine.json)
· [Complete first-order native replay](../su_full_jet_census_20261206/data/reverse-ward-nine-native.json)

The new identity is

$$
\boxed{\{Q_2,\bar P_0\}+\{Q_1,\bar P_1\}=0.}
$$

It holds in unrestricted colour coordinates through seven total Taylor slots
on the active inputs. No $\bar P_2$ is supplied, and there is no second-order
gauge remainder. The computation expands the four composites separately,
including all Taylor coefficients, exterior signs, metric contractions and
three choices of the middle vertex in $Q_2$. The native coefficient of the
two-loop graph is $-1/6$.

| First input colours | Input assignments | Rational output equations | Nonzero coefficients before summing the four composites |
|---|---:|---:|---:|
| 0, 1 | 22576 | 394887 | 889451 |
| 2, 3 | 22576 | 374574 | 845074 |
| 4, 5 | 22576 | 394887 | 889451 |
| 6, 7 | 22576 | 380800 | 846896 |
| Total | 90304 | 1545148 | 3470872 |

The total contains 1,152 two-input and 89,152 three-input assignments. All
64 ordered colour pairs and all 512 ordered colour triples occur for each
admissible letter multiset, except inputs that are identically zero because
an odd coordinate repeats. Some permutations of repeated even letters give
the same polynomial; the table counts assignments rather than distinct
polynomials. Each shard covers the same 194 admissible letter multisets.
[Complete rational calculation](second_reverse_ward.py) ·
[All four replay receipts](data/narrow-target.json)

The four composites have net scalar-flavour shift $(-2,-1,-2)$ for the
selected shear. A two- or three-input word with insufficient flavour degree
therefore has identically zero output. A single input cannot contain the five
required flavour slots. These are exact degree exclusions, and the remaining
words are exhausted by the enumeration. No colour or nonzero output
coordinate is discarded.

Both supercommutators have differential order at most three. Indeed, the
orders of $Q_2,\bar P_0$ are three and one, and the orders of
$Q_1,\bar P_1$ are two and two; the highest symbols cancel in the graded
commutator. The difference annihilates constants. Its values on all products
of at most three coordinates therefore determine its action on any longer
word by the graded Leibniz expansion. Seven slots on every active triple is
the precise scope of this certificate, rather than a bound on the total
number of slots in the operator.

As a separate normalization check, literal native trace reconnections and
the new coordinate implementation agree on all coefficients of six complete
controls. They include a zero cubic control, single and multiple traces, an
input scalar jet, and a gaugino jet. The five nonzero controls give
$72+72+72+72+144=432$ rational output-coordinate comparisons.
[Independent trace check](review_trace_normalization.py) ·
[Complete coefficients](data/trace-normalization.json)

The independent colour argument proves that these colour evaluations detect
the universal Lie-algebra tensors involved. Its six-dimensional tree test
has determinant 128, and its one-cycle test retains the Killing form.
Consequently the same finite Taylor-slot identity holds for every metric
Lie algebra. [Colour proof and its precise scope](UNIVERSAL_COLOUR.md) ·
[Independent colour calculation](universal_colour.py)

## Descent with every first correction retained

Let $X_0,X_1$ denote an arbitrary gauge-invariant source and first correction
in the existing convention, so

$$
Q_0X_0=0,\qquad Q_1X_0+Q_0X_1=0.
$$

The first correction of $\bar P_0X_0$ is
$\bar P_1X_0+\bar P_0X_1$. The complete lower equation is

$$
\begin{aligned}
&Q_0(\bar P_1X_0+\bar P_0X_1)+Q_1\bar P_0X_0\\
&=-\bar P_1Q_0X_0-\bar P_0(Q_1X_0+Q_0X_1)=0.
\end{aligned}
$$

At the next order the new identity gives

$$
\begin{aligned}
&Q_2\bar P_0X_0+Q_1(\bar P_1X_0+\bar P_0X_1)\\
&=-\bar P_0(Q_2X_0+Q_1X_1)-Q_0\bar P_1X_1
  -\bar P_1(Q_1X_0+Q_0X_1)\\
&=-\bar P_0(Q_2X_0+Q_1X_1)-Q_0\bar P_1X_1.
\end{aligned}
$$

Thus the induced second differential anticommutes with the classical reverse
Taylor operation on its page. The argument permits every homogeneous
addition to $X_1$, and the displayed last term is an actual classical
boundary. The first-order gauge remainder vanishes because the full
correction remains invariant. No particular first correction is fixed.

The source module has total Taylor degree fourteen and length ten. Every
active triple uses at most $14-(10-3)=7$ slots, and every active pair uses at
most $14-(10-2)=6$. Its first correction has degree thirteen and length nine,
with pair bound $13-(9-2)=6$. Incoming first-page boundaries of the source
have degree fifteen and length ten, with pair bound $15-(10-2)=7$.
The first-order certificate through nine slots consequently ensures that
the entire source second page, including its boundary quotient, is a Taylor
module. These bounds hold at every weight of the full module, including
weights beyond physical level 30.

All operations are defined directly on the full invariant colour-polynomial
algebra. An exact finite-colour trace identity is the zero polynomial, and
each of these differential operations takes it to zero. The argument
therefore descends through every finite-colour relation without choosing a
smaller trace space or a particular homogeneous correction.

Signed dotted and flavour permutations give all six reverse shears. Together
with the exact forward Taylor operations and the ordinary dotted and flavour
rotations, the new identity makes $d_2$ a Taylor intertwiner with the native
weight shift $(2,2\mid-2,-2,-2)$.

## Complete source exclusion

The unique length-nine Cartan-kernel copy in the nineteen derivative-free
Taylor summands is the diagram $(3,3,3,3)$. Its highest weight, with the two
even dotted entries first, is

$$
(3,3\mid2,2,2).
$$

Its source under a nonzero second differential would have highest weight

$$
(3,3\mid2,2,2)-(2,2\mid-2,-2,-2)
=(1,1\mid4,4,4).
$$

For a polynomial Taylor diagram, the two even labels are its first two row
lengths. Each odd label is the number of boxes in the corresponding one of
the first three columns below the second row. A positive third odd label
requires a third column below the second row, hence a second row of length
at least three. The required second row has length one. There is no such
polynomial source. Direct enumeration of every degree-fourteen polynomial
Taylor diagram gives the same exclusion.

This excludes every source, including arbitrary copies of the two previously
identified source types and all their allowed corrections. It settles the
following complete target channels:

| Level | Dotted-first source | Dotted-first target | Target dimension | Second-differential rank |
|---|---|---|---:|---:|
| 29 | $(1,0,5,4,4)$ | $(3,2,3,2,2)$ | 6 | 0 |
| 30 | $(1,1,4,4,4)$ | $(3,3,2,2,2)$ | 1 | 0 |

The full target multiplet has dimensions

$$
1,6,15,20,15,6,1
$$

at levels $24,25,26,27,28,29,30$. The inherited product construction gives
closed completions for all 64 classes, and the first-order reverse identity
already excludes their incoming first differential: the required source
highest weight would be $(2,2\mid3,3,3)$, again incompatible with a third
column below the second row. The only third-order source is the
derivative-free length-eleven charge $(0,0,5,5,5)$ at level 30; its complete
cohomology has closed completions. Both dotted target degrees are at most
three, so an order above three would require a negative dotted source
degree. The new second-order
exclusion therefore completes formal all-order survival of this entire
multiplet. [Inherited kernel and closed completions](../su_full_jet_census_20261206/data/su3-degree12-restriction.json)
· [Earlier complete incoming-channel inventory](../su_full_jet_census_20261206/data/su3-narrow-ward.json)
· [New source and all-weight certificate](data/narrow-target.json)

The wider degree-twelve diagrams are separate. For example, the diagram
$(6,5,1)$ has the polynomial second-order source $(4,3,3,3,1)$, so the present
highest-weight exclusion does not settle its map or its Cartan kernel.

## Exact scope for future length blocks

For a degree-twelve second-order target of length $Y$, the source has degree
fourteen and length $Y+1$. The largest active triple uses $16-Y$ Taylor
slots. The second-order composite itself uses first-correction coefficients
through $15-Y$ slots. To assert the full source second-page Taylor-module
structure directly, its incoming first-page boundaries require the
first-order Ward identity through $16-Y$ slots. The current first-order
identity is verified through nine, and the current second-order identity
through seven.

| Target length | Required second-order triple bound | First-correction coefficients used inside that identity | Required first-order bound on the full source second page | New second-order verification needed |
|---:|---:|---:|---:|---|
| 9 | 7 | 6 | 7 | None |
| 8 | 8 | 7 | 8 | Through eight slots |
| 7 | 9 | 8 | 9 | Through nine slots |
| 6 | 10 | 9 | 10 | Through ten, plus the stated first-order extension |
| 5 | 11 | 10 | 11 | Through eleven, plus the stated first-order extension |
| 4 | 12 | 11 | 12 | Through twelve, plus the stated first-order extension |
| 3 | 13 | 12 | 13 | Through thirteen, plus the stated first-order extension |

At level 29 the source has thirteen flavour slots and therefore at least
five letters. At level 30 it has twelve flavour slots and at least four
letters. These lower-length cases cannot be discarded by the present
slot-seven calculation.

The complete polynomial highest-weight test at target degree twelve leaves
exactly these five possible pairs:

| Target diagram | Polynomial second-order source diagram |
|---|---|
| $(7,5)$ | $(5,3,3,3)$ |
| $(6,6)$ | $(4,4,3,3)$ |
| $(6,5,1)$ | $(4,3,3,3,1)$ |
| $(5,5,2)$ | $(3,3,3,3,2)$ |
| $(5,5,1,1)$ | $(3,3,3,3,1,1)$ |

The last two source diagrams have width three and are generated from
completed derivative-free classes. The first three require their own full
Cartan or map certificates. The table is a necessary representation test,
not a nonzero map calculation, and applies to a length block only once its
required Ward bound is supplied.

The faithful six-probe colour certificate suggests an exact next
calculation: test all required Taylor patterns on those six five-leg tensor
evaluations, together with the nonzero three-leg Killing probe. A valid
implementation must lower the three input indices with the unchanged trace
metric and polarize both output coordinates, including repeated even and
odd output letters. Its complete tensor span would then justify the smaller
number of colour evaluations. No such higher-slot result is claimed here.

The [complete wider cochain census and stopped native attempt](WIDE_ATTEMPT.md)
retain all 72 parity counts for the three remaining wide diagrams. The
unfinished native solve produced no rank or Cartan-kernel certificate.

## Replay

Use the [pinned native checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/0b2e1a6724361fb2666089bfbe0c1a36a23d48a1)
as `production`, or any checkout containing the identical files. Every
native source hash is checked before computation; the current repository
supplies the already certified first-order coefficients. No private or
quarantined inputs are used.

~~~sh
python -B second_reverse_ward.py --repository "$production" --first-colours 0 1 --verify data/colours-01.json
python -B second_reverse_ward.py --repository "$production" --first-colours 2 3 --verify data/colours-23.json
python -B second_reverse_ward.py --repository "$production" --first-colours 4 5 --verify data/colours-45.json
python -B second_reverse_ward.py --repository "$production" --first-colours 6 7 --verify data/colours-67.json
python -B review_trace_normalization.py --repository "$production" --verify data/trace-normalization.json
python -B universal_colour.py --verify data/universal-colour.json
python -B decide_narrow_target.py --verify data/narrow-target.json
~~~

The result concerns the formal relative holomorphic jet complex in the
repository's fixed normalization. It is not an instanton or finite-coupling
physical energy calculation.
