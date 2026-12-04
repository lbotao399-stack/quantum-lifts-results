# Final independent review: F-B08 structural reduction and uniform output

Date: 2026-12-04, Asia/Shanghai.

## Verdict

**Accept F-B08, two points, under its unchanged four conditions.** The
earlier review correctly withheld this conclusion because a conditional
algorithm and three successful powers did not establish the registered
unbounded positive-output family. The new uniform proof closes that
specific gap without changing the frozen family, target convention,
implementation or output contract. All three required complete tasks now
have independent verification receipts and all 21 targeted corruptions
were rejected.

This final review supplements the earlier
`2026-12-04-structural-sft-review.md` and
`2026-12-04-normalized-coefficients-review.md`. It does not replace their
complete finite-ideal, projector-wording and coefficient-formula checks.
No frozen source or proof was edited during this review.

## 1. Independent exact checks

`structural_uniform_independent_check.py` uses Python `Fraction`
polynomials. It imports neither the uniform generator, its FLINT
polynomial implementation, its adjugate nor its interpolation routine.
Explicit elimination in the three-coordinate minor independently checks:

- all `56*257=14392` full finite-row span identities;
- all 56 score-span identities and all 56 polynomial-functional identities;
- all 257 cleared source-continuation identities;
- every first-image coordinate at each of the eight original exact runs;
- every original raw and final third coordinate, including its sign;
- every required execution/source/relation hash, frozen implementation
  match and targeted-corruption count;
- the endpoint falling-factorial zeros and the exact positivity identity.

The independent receipt contains **16,919 passed checks**. The earlier
coefficient audit additionally performed 417 exact comparisons against
literal original trace-log and Cartan products, covering raw, ordered,
closed-factor and Cartan conventions. The source evaluator was checked
against the original Pfaffian coefficient, including an active core absent
at p=6 but nonzero at p=7.

## 2. Uniform completeness and degree bounds

The lower-target argument is not limited to the chosen three correction
rows. The complete grade-zero and grade-one finite kernels vanish by
the strict whole-weight ghost-capacity bounds. At grade two, finite-ideal
straightening reduces the entire relevant presentation to the 56 rows
already audited independently. Its adjacent-swap primitives stay inside
the same finite ideal, and the complete preceding adjoint annihilates the
scalar/scalar swap ambiguity. This is why the discarded paths contribute
no untested finite-relation score.

The exact lower adjoints are polynomial in the defining dimension:
39 and 1362 complete entering columns verify the two adjoint identities.
Pure bilinears are inert because the first quantum operation needs three
scalar slots across its two inputs, while a pure-bilinear letter has none.
The one-second-jet restriction leaves only the two-scalar-jet/scalar pair.
Pure even factors introduce no spectator Koszul sign.

For the uniform source calculation, an ordered six-scalar core has at
most six odd letters: a non-pure even trace consumes at least as many
scalars as odd letters. Inverting one quantum reconnection introduces at
most two pure factors and replaces two marked odd outputs by scalar
ancestors. Thus a queried nine-scalar source core has at most eight odd
letters. The bounds apply to all incident cores, including the adjacent-
mark case; they are not inferred from the maximum seen at p=6.

Removing literal pure-factor powers gives the exact degree bounds:

| Quantity | Core/spectator argument | Degree at most |
|---|---|---:|
| Source coefficient | offset at most 7, at most 3 finite pure selections | 4 |
| Complete first image | source bound and one affine colour contraction | 5 |
| Ordered finite-relation row | offset at most 5, at most 4 finite pure selections | 3 |
| Finite-relation second score | raw row degree at most 2, second dual degree at most 2 | 4 |
| Raw third pairing | source core has at most 6 odd letters; degrees 3+1+2 | 6 |

The closed-factor row removes one pure factor and has one fewer possible
finite selection, so it obeys the same degree bound. The degree follows
from the original exact factorial/binomial expansion, not from fitting
the observed small-degree answers.

An unavailable endpoint core contributes a falling factorial containing
`(p-6)(p-7)...(p-5-t)`. For `6<=p<6+t`, one of these literal factors is
zero. Thus a negative would-be spectator count means an absent term,
without evaluating a negative factorial. The ordered core basis is
already saturated at p=6: every non-pure balanced core uses at most three
ghosts of each species, hence leaves at least one pure factor there.
The lower-adjoint core bank likewise has enough spectators at p=6.

The first-coordinate residual cleared by `p-5` has degree at most six.
The cleared final third coordinate has degree at most seven. The eight
distinct registered evaluations p=6 through p=13 therefore prove the
corresponding identities. This is a degree-certified identity argument,
not empirical continuation beyond the measured points.

## 3. Uniform finite descent and the nonzero result

The complete finite-row matrix has the minor

\[
\begin{pmatrix}
-3&4&6p-4\\
-3&4&5p+1\\
0&-1&-1
\end{pmatrix},\qquad \det=3(p-5)>0.
\]

Every one of the 56 complete rows lies in this span over the polynomial
ring, and the corresponding second score satisfies the same identity.
The polynomial functional supported on the three selected coordinates is

\[
48(5p^2-31p+24),\quad48(17-3p),\quad48(3p-16).
\]

It reproduces all 56 scores, so every relation among the presentation
rows is annihilated. The complete lower adjoint identities then retain
all homogeneous correction freedom. Dotted singlet projection preserves
this entire balanced relation space; no claim that each individual row
pairing is invariant under that projector is needed.

The uniform continuation coefficients on rows 1, 9 and 18 are

\[
\frac{15p(p-3)}{2(p-5)},\qquad-\frac{15p}{p-5},\qquad-15p.
\]

They reproduce every one of the 257 first coordinates. Their second-score
contribution is `1080p(p-5)(p-2)`. Adding the raw third polynomial gives

\[
-360(p-2)(p^2-p-18)+1080p(p-5)(p-2)
=720(p-2)(p^2-7p+9).
\]

The raw canonical bulk is -2, the ordered bulk is +2 and the Cartan bulk
is -4. Their bookkeeping factors were checked separately. In particular,
conversion to the original target contributes
`(-1)^p*(-2)^(p-6)=2^(p-6)`; no source or target is rephased to make the
answer positive. Consequently, for every integer p at least six,

\[
d_3[O_0]=\frac{720\,2^{p-6}}{(p-6)!}
             (p-2)(p^2-7p+9)[S^p]\ne0.
\]

The strict sign is exact:
`p-2>=4` and `p^2-7p+9=(p-6)(p-1)+3>=3`.
This closes the originally missing unbounded positive-output contract.
For even defining dimension, the colour-reflection-odd sector cannot
contribute to the even target because both native operations preserve
that symmetry; its omission from the even target calculation is justified.

## 4. Asymptotic eligibility and bit work

The reference audit includes both eligible complete pinned native
methods, including the later published complete solver, rather than only
the slowest historical attempt. Each performs the unchanged full Cartan
conversion on the required row
`Tr(phi_1^2) Tr(phi_2^2) Tr(phi_3^2) S^(p-2)`.
Its p+1 labelled factors generate at least `2^p` distinct set partitions:
choose any subset of the last p labels to join the first label and leave
the others singleton. The fixed code visits these before rejecting
ghost overload. This is an actual operation lower bound and remains a
bit-work lower bound even if arithmetic and all other reference stages
are granted unit or zero additional cost.

The new Cartan conversion enumerates only the at most six scalar-bearing
factors. Its falling-factorial assignment coefficient is justified by a
bijection with all surviving labelled partitions. The independent
conversion instead assigns to distinct output planes and includes all
remaining multiplicity factorials. The 56-row SFT reduction removes the
other unbounded relation-character enumeration while preserving the
complete scientific output.

The frozen cost proof bounds every queried native core by 23 letters and
thus the core inventory by `34^24<2^123`. Matrix dimensions are bounded
independently of p. Raw trace-log integer accumulation is bounded by
`2*6^23<2^63`; its backend also checks every operation for overflow. The
unbounded product coefficients retain factorials, powers and exact
falling factorials with `O(p log p)` bit lengths. Fixed-dimension rational
elimination and the explicitly counted projector factors preserve a
polynomial bit bound.

The conservative full accounting includes source construction, both
complete adjoints, every finite row and presentation-kernel direction,
all first-image reconstruction, independent original-log source queries,
literal spectator multiplication, direct native verification, corruption
checks, serialization and the executable operator DAG. Its stated bound
is `2^8192*(p+1)^24` bit operations. Therefore the ratio to the shared
reference lower bound is at most

\[
\frac{2^{8192}(p+1)^{24}}{2^p}\longrightarrow0.
\]

The comparison is for the same complete operator-DAG output format used
by the references. It does not promise polynomial cost for later full
cochain expansion or arbitrary subsequent coefficient queries. The
historical Dot replay imports missing source/lower-relation answers and
does not satisfy that fresh generative contract; the Bell lower bound
is correctly not asserted for a hypothetical completed Dot method.
There is no claim of a universal lower bound for all possible algorithms.
The actual timings supply provenance, not a constant-factor speed claim.

## 5. Required panel and strictly harder tasks

| Task | p | Defining dimension | Native level | Original third coefficient | Complete independent verification |
|---|---:|---:|---:|---:|---|
| Fixed panel | 6 | 11 | 36 | 8640 | Passed; 7/7 corruptions rejected |
| First new harder task | 9 | 14 | 54 | 181440 | Passed; 7/7 corruptions rejected |
| Second new harder task | 10 | 15 | 60 | 149760 | Passed; 7/7 corruptions rejected |

The same frozen implementation hashes and identical scientific output
requirements are recorded for every task. The five additional uniform
grid points remain accurately labelled construction-only runs; they are
not counted as extra fully verified benchmark tasks. The three required
tasks already have the complete decisive replays. Source and receipt
hashes for all eight points are preserved in the independent review
receipt.

No relaxation of F-B08, survivor scope, prerequisite, score weight,
parameter domain or benchmark task was needed for this acceptance.
