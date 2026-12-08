# Complete mixed-flavour fortuitous discovery

The constructor now keeps **every native fermion-degree summand** in a
mixed-flavour charge block and eliminates the complete differential jointly.
A source with degree three and a source with degree five can both map into
degree four; their images must meet in the same target coordinates.

**All 39 prospectively registered tasks are independently accepted.**
Four complete mixed-flavour columns have zero classical fortuity at every
permitted length. The known positive regression is recovered exactly, the
larger mixed-flavour task with 730 source identities has a proved zero quotient,
and a separate mixed task reconstructs all 20 rational source identities through
the full solver. The panel has **38 zero quotients and one known positive**.
No primitive novelty, quantum-lift decision or new score point is claimed.

[Registration](REGISTER.json) · [Proof clarification](REGISTER_ADDENDUM.json) ·
[Complete relative-image method](PROOF.md) ·
[Zero-only modular theorem](MODULAR_ZERO_PROOF.md) ·
[Machine result ledger](PANEL.json) · [Independent coupling audit](COUPLING_REVIEW.md) ·
[Complete nonacyclic mixed overlap](MIXED_OVERLAP.md).

## The new complete results

All entries use `Sp(3)=USp(6)` and the unchanged native dotted-first weight
order `(n_plus,n_minus,theta_1,theta_2,theta_3)`.

| Native weight | Complete lengths | Classical fortuitous quotient dimensions |
|---|---|---|
| `(2,2,3,1,0)` | `0,1,2,3,4,5,6,7,8` | `0,0,0,0,0,0,0,0,0` |
| `(2,2,2,2,0)` | `0,1,2,3,4,5,6,7,8` | `0,0,0,0,0,0,0,0,0` |
| `(2,2,2,1,1)` | `0,1,2,3,4,5,6,7,8` | `0,0,0,0,0,0,0,0,0` |
| `(3,2,3,1,0)` | `0,1,2,3,4,5,6,7,8,9` | `0,0,0,0,0,0,0,0,0,0` |

Thirty-three blocks have an exact character/connecting-map zero bound. The
two formerly unresolved blocks require actual coupled native differentials:

| Weight and length | Complete source degrees and dimensions | Complete stable → finite target | Rational image ranks: stable, finite, identities | Fortuity |
|---|---|---|---|---|
| `(2,2,3,1,0)`, length 7 | degree 3: 187; degree 5: 24 | `63 → 62`, degree 4 | `59,59,0` | `59-59-0=0` |
| `(2,2,2,2,0)`, length 7 | degree 3: 128; degree 5: 38 | `67 → 64`, degree 4 | `61,61,0` | `61-61-0=0` |

The remaining four native-map tasks also pass independent complete replay:

| Weight and length | Complete stable source → target | Complete finite source → target | Source identities | Rational image ranks | Fortuity |
|---|---|---|---:|---|---|
| `(3,3,5,0,0)`, length 9 | `2870 → 1455` | `2689 → 1281` | 181 | `1198,1081,116` | `1198-1081-116=1` |
| `(3,3,4,1,0)`, length 10 | `6250 → 1171` | `5520 → 941` | 730 | `1171,941,230` | `1171-941-230=0` |
| `(3,2,3,1,0)`, length 7 | `1957 → 1170` | `1957 → 1150` | 0 | `865,865,0` | `865-865-0=0` |
| `(3,2,3,1,0)`, length 8 | `1170 → 272` | `1150 → 257` | 20 | `272,257,15` | `272-257-15=0` |

The positive regression falls through the zero-only test and reconstructs the
full rational quotient, including the known 1,815-term representative and
separating pairing `[[1]]`. It is a regression control, not a new discovery.
The stress task retains degree-five and degree-seven source pieces mapping
jointly into degree six. Its complete modular source-identity kernel has 730
directions; their image has rational rank 230 by zero-bound saturation.

The supplemental length-eight task deliberately disables the modular shortcut.
It reconstructs all 20 rational source identities, certifies their finite zeros
in characteristic zero, computes their complete rational image rank 15, and
closes the full quotient. Source degrees four and six both map into degree five;
this is an actual mixed-flavour full-rational computation.

The two independent complete small replays reconstruct **80,271 native frame
coordinates** and check all **377 literal source derivatives**. Every small
column block also passes an independent character reconstruction using literal
rim-strip calculations. The repeated zeros are classical fortuity statements;
ordinary finite cohomology is a separate quantity. Across all six native-map
tasks, independent replay checks **51,854,220 native frame coordinates**, all
**12,624 literal source derivatives**, and **1,532,970 bounded-CRT zero
coordinates**. Separate literal checks verify all **37,872 raising equations**
on these complete differential images; the initial, stress and
[final raising receipts](DIFFERENTIAL_RAISING_FINAL.json) retain every row.
No character-only block is counted as a native matrix replay.

## Coupling and the complete quotient

The earlier single-flavour solver could use one fermion degree in each
length. This package instead generates all highest-weight pieces, verifies
each against complete characters, concatenates every piece, and applies the
literal native differential to the entire source. Complete finite evaluation
frames are assembled by the inherited jet-order/type skeleton decomposition;
their exterior degree is recorded independently for each skeleton.

The resulting relative-image calculation is unchanged mathematically:

```text
(image(Q0 on the complete stable source) intersect outgoing finite identities)
    / Q0(all finite source identities).
```

Its dimension is the stable-image rank minus the finite-image rank minus
the identity-image rank. No stable-acyclicity assertion is used. All source
identity directions remain available, and none of the cross-degree image
cancellations is removed by a degree-by-degree quotient.

The implementation includes complete formal bases and dimensions, literal
nilpotence checks, exact rational sparse stable ranks, complete native finite
frames, rational reconstruction of full identities when needed, and exact
closed representatives with rational duals for nonzero quotients.

## The zero-only shortcut

Before reconstructing every rational identity, the solver may prove that the
complete quotient has dimension zero. A character-saturated integral source
frame and a maximal minor that remains invertible modulo the chosen prime
identify the modular kernel with reduction of the entire rational identity
space. The differential is then applied to that whole kernel.

The modular finite-image and identity-image ranks are rigorous **lower
bounds** for their rational ranks. Subtracting them from the exact rational
stable-image rank gives an upper bound for fortuity. Only an upper bound of
exactly zero is accepted. If the bound is positive, the ordinary full rational
constructor continues. An unlucky prime or unsupported arithmetic never
becomes a zero certificate.

`MODULAR_ZERO_PROOF.md` states the integral-kernel argument, bounds and
implementation contract. `MODULAR_ZERO_REVIEW.json` contains the independent
generic controls. The new shortcut is a certificate-producing optimization;
it is not a change of normalization or a replacement of rational rank by an
unqualified modular rank.

## Scope and limits

Inputs are Sp rank at least three, nonnegative dominant native dotted and
flavour weights, and an admissible length. The previous divided-Taylor
letters, trace signs, finite-colour representation and `Q0` are unchanged.
All native derivatives and every flavour type in those charges are retained.

The registered numerical window is the three columns above plus two separate
tasks: the known Sp(3) weight `(3,3,5,0,0)`, length-nine positive regression,
and Sp(3) weight `(3,3,4,1,0)`, length-ten stress task with 730 source identity
directions. All original 29 tasks are independently accepted.

[The supplementary registration](REGISTER_SMALL_STRESS.json), published at
commit `d044e69e1034f54f2d4e0370195332882b4b476b` before its target calculations,
adds every length zero through nine of Sp(3) weight `(3,2,3,1,0)`. It requires
the full rational route at length eight, thereby exercising mixed-flavour
identity reconstruction separately from the zero-only shortcut. Its
ten tasks are now all independently accepted. The full registered domain is
39 tasks: 37 blocks in four complete columns plus the separate known positive
and larger mixed stress controls.
A complete answer in these selected columns is not a complete physical level
census or a classification of primitive generators.

Backend limits remain explicit: finite frame retry limits, exterior-degree
and alphabet limits, signed-integer input guards, exact-rank coefficient
limits and rational reconstruction prime limits. A stopped or unsupported
task remains unknown. No SU2, Sp1 or SO3 scan is included.

## A complete nonacyclic mixed example

The independently authenticated length-seven target and length-eight source
bases at weight `(3,2,3,1,0)` agree literally, including their degree order.
The adjacent complete maps therefore give

```text
stable H8 = 1170 - 865 - 272 = 33;
finite H8 = 1150 - 865 - 257 = 28;
identity H8 = 20 - 0 - 15 = 5;
identity H9 = (272 - 257) - 15 - 0 = 0.
```

Every one of the 272 terminal length-nine derivatives is checked to vanish.
The total native charge is nine and every admitted letter has positive charge,
so length ten is empty; independent characters confirm both terminal zeros.
The complete exact sequence has dimensions

```text
0 -> 5 -> 33 -> 28 -> 0,
```

with successive map ranks `0,5,28,0`. Five stable classes vanish under finite
specialization, and all 28 finite classes have stable `Q0`-closed preimages.
Thus zero fortuity here coexists with nonzero stable and finite cohomology.
This supplies a genuine mixed-flavour check of the method without any stable
acyclicity assumption. It makes no quantum-lift or physical protection claim.
[MIXED_OVERLAP.json](MIXED_OVERLAP.json) authenticates the complete input
packets, literal basis equality and independent terminal derivatives.

## Independent checks and provenance

The reviewer reconstructs complete native frames with the historical
matrix/exterior implementation, checks every native differential row and
raising equation, independently recounts character dimensions, and verifies
rational ranks with separately assembled FLINT components. For the shortcut,
it builds the modular identity kernel independently and checks the finite
and identity image minors. Zero-bound saturation also determines the exact
rational ranks recorded in the table.

The prospective registration was published before task-dependent computation
at commit `e3624bf25419cba5b96a8ada305ac5ca98da3c99`. The clarification preserves
the task window. Every constructor has start/end source pins, exact output
hashes, an enclosing runner receipt, a retained log and a separate independent
review receipt. The assembler authenticates these bytes and does not promote
an unreviewed constructor to scientific acceptance.

Both initial Y7 runs used the preserved initial source snapshot. A subsequent
generic API dtype guard was added to the modular helper; all native production
inputs were already signed integer arrays. The guarded snapshot precedes the
remaining tasks. The reviewer authenticates changed producer bytes from the
exact archived executed sources. An initial reviewer archive-schema error is
retained in its original log; it occurred before the mathematical replay and
was followed by a successful complete replay.

One initial positive-control reviewer process overlapped the large stress
constructor, contrary to the registered one-heavy-process policy. It was
stopped with exit code 130; its log and interruption receipt are retained. The
positive review was subsequently rerun successfully after the constructor
finished, and the stress review ran serially under the bounded review wrapper.
This temporary policy deviation is not omitted from the execution record.
The package makes no controlled performance or Pro-budget claim.

## Observed large-task resources

The large stress constructor's enclosing runner wall time is
`227,467,380,198 ns`, with `226.684321` child CPU seconds. Its internal parent
peak RSS is `1,164,784 KiB`. The independent complete replay takes
`285,553,436,235 ns` wall time and records `2,293,048 KiB` parent peak RSS.
These are separate observed runs, not a repeated-trial performance comparison.

The exact constructor stage differences identify the current cost:

| Consecutive stage | Wall time (ns) |
|---|---:|
| Literal `Q0`, `Q0²` and complete stable-image rank stage | 5,734,861,593 |
| Complete finite source frame | 149,402,791,686 |
| Complete finite target frame | 13,562,547,186 |

The first row is not an isolated elimination benchmark. Complete finite source
frame construction is the dominant observed stage, so directly generating and
certifying the much smaller identity space is a concrete next optimization.
No speed ratio is inferred from this decomposition.

## Running and resuming

Python with NumPy, SciPy and python-flint, plus a C++17 compiler and GMP
headers/libraries, is required. Run from the repository root:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -B algorithms/discovery_mixed_20261205/run_panel.py --tasks all --workroot /tmp/new-mixed-panel
```

The supplementary complete column uses its own published registration:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -B algorithms/discovery_mixed_20261205/run_panel.py --registration algorithms/discovery_mixed_20261205/REGISTER_SMALL_STRESS.json --tasks all --workroot /tmp/new-small-mixed-column
```

That registration automatically forces the full rational variant at length
eight. The registration allows 600 seconds per small/control task and 1,200 seconds
for the stress task. The wrapper bounds the entire process group, sends
termination at the deadline, allows five seconds, then kills remaining
descendants. Independent review is a separate recorded stage:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -B algorithms/discovery_mixed_20261205/independent_review.py --workdir /tmp/new-mixed-panel/sp3-w2-2-3-1-0-y7 --output /tmp/new-mixed-panel/sp3-w2-2-3-1-0-y7/independent_review.json
```

Use `--resume` only for completed packets with identical producer pins and
execution variant. Failed or partial directories are retained; a new attempt
uses a fresh workroot. `--disable-modular-zero` forces the full rational path
for a separately recorded comparison. `--keep-going` preserves an unknown
task while continuing the remaining registered tasks.

No end-to-end speed ratio or performance gate follows from this checkpoint.
The result ledger retains observed run costs without presenting their sum as
an enclosing campaign timer.
