# Independent review of the three-task transfer certificate

This reviews the existing F-B07 award in
[the frozen transfer packet](../transfer_20261212/README.md). It supplies
no new discovery or additional score. The original native equations,
finite identities, complete boundary domains and arbitrary homogeneous
corrections are retained.

The direct checks are recorded in [transfer-batch-review.json](transfer-batch-review.json)
and [transfer-sp-review.json](transfer-sp-review.json). Reproduce them with:

```bash
python -B algorithms/orthogonal_completion_20261212/replay_transfer_sp.py
python -B algorithms/orthogonal_completion_20261212/check_transfer_batch.py
```

The second command independently authenticates the receipts, enumerates
the orthogonal windows, evaluates the two fixed scalar detector
functionals and checks the exhaustive charge cutoffs. The first rebuilds
the frozen symplectic path routine in a temporary directory and runs only
its independent direct reviewer, on one CPU. No producer search or
orthogonal representative construction is rerun. Neither command applies
a projection. The inherited orthogonal highest-type representative and
the full mathematical presentation theorems are identified explicitly
below as shared proof inputs.

## Prospective registration and all three resource records

The common generic freeze is commit
`fc1535f2435920200f2cb27b77cf880d38296c1e`; the disclosed tasks are in
`e372f0d2a1e14515299e1a5c455d061bbe29fc4b`. Their publication metadata
places the freeze at 2026-12-12 02:43:29 UTC and the disclosure at
03:13:35 UTC. The first generation starts at 03:13:37.347220 UTC.
The checked source manifest authenticates sixteen available source and
proof files. The binary is rebuilt for the post-trial replay, rather than
being silently substituted in the historical resource record.

The registered first-byte draw gives defining dimension 50, defining
dimension 82 and symplectic rank 5. The original transcript contains the
three starts, three disclosures and three capped byte-copy operations,
followed by generation, review and finish for each slot. All clocks start
before any disclosure; all three disclosures precede any generation. The
nine worker intervals are disjoint. Every recorded stage succeeds, has
an empty policy log and authenticates unchanged source and prior outputs.

| Task | Charges, scalar first | Letter count | Elapsed nanoseconds | Charged CPU seconds | Peak recorded aggregate resident bytes | Final workspace bytes |
|---|---|---:|---:|---:|---:|---:|
| SO(50) | `(36,10,7;0,0)` | 52 | 7,358,859,632 | 18 | 30,801,920 | 80,637 |
| SO(82) | `(68,10,7;0,0)` | 84 | 9,276,471,739 | 18 | 30,801,920 | 80,751 |
| Sp(5) = USp(10) | `(9,2,2;1,1)` | 13 | 79,575,022,886 | 87 | 424,943,616 | 103,550 |

The aggregate charges, including the three one-second CPU caps on the
disclosure copies and all final receipt bytes, are exactly

\[
\begin{aligned}
\text{elapsed nanoseconds}&=79\,888\,582\,649<3\,600\,000\,000\,000,\\
\text{CPU seconds}&=18+18+87+3=126<14\,400,\\
\text{workspace bytes}&=80\,637+80\,751+103\,550=264\,938
 <10\,737\,418\,240,\\
\text{peak recorded aggregate resident bytes}&=424\,943\,616
 <17\,179\,869\,184.
\end{aligned}
\]

The worker address-space cap plus its controller reservation equals the
16 GiB envelope; the shared CPU affinity is exactly `[0,1,2,3]` and the
workers are serial. The earlier workspace counters total 263,885 bytes;
the 1,053-byte increase consists of final receipts and is included above.
The evidence therefore satisfies the single combined resource envelope,
as well as every individual envelope. This later review cannot replace
any missing timed step, and none was missing.

## Immutable eligibility and exposure

The source tests F-B06 and F-B07 were compared byte for byte in their
scope, acceptance conditions, protocols, dependencies and required
artifacts with the original benchmark at
`cde4e5b59cc3a3af8224fe38805447a410c0d26a`. No test was weakened.
F-B06 requires a previously unknown independent primitive and a complete
lift decision from an unseeded registered window. F-B07 additionally
requires three inequivalent post-baseline seed families, two gauge
series, three fresh successful workspaces and a common solver/windows
freeze before all three trials.

The new checker reads the historical Git objects, establishing that all
sixteen source and proof files, the complete source manifest, both
backends, the dispatcher, registration and novelty rules already have
their present bytes at the generic freeze. That commit is an ancestor
of the disclosure. All three task files equal their original published
disclosure bytes and each independently satisfies the frozen random-byte
rule. Thus the claimed advance freeze is authenticated independently of
the final receipt's unchanged-source flags.

The decisive prior-exposure documents were read at the immutable public
comparison commit `15da754de5c0db94a3d17b5f3c6d97e69915efb5`:

| Prior input | Established scope | Why it does not supply the Sp(5) trial answer |
|---|---|---|
| `symplectic_family_20261204/README.md` | Growing charges, complete possible order list and an obstruction to uncorrected odd quantum transport | It expressly leaves Sp(5) existence and a uniform primitive family unproved and requires a new candidate-free Pro trial for Sp(5). |
| `sp4_discovery_20261204/README.md` | One native parent at Sp(4), length 11 | Its construction domain is explicitly a singleton. It disclaims an unbounded symplectic construction. Rank substitution changes the finite ideal and does not transport its closure or detector. |
| `sp4_discovery_20261204/novelty_review.json` | The full earlier public graph, including Sp(2), Sp(3), the old fixed-charge rank theorem and linked manuscripts | The positive older seeds have fixed ranks and lengths. The uniform rank theorem concerns a fixed native grading and has zero cohomology at higher rank; its correction-slot list is not a growing-length family construction. |

The first document supplies an allowed charge window, not a candidate,
identity matrix, correction chain, primitive multiplicity or page answer.
The old all-rank terminal/Cartan statements and unitary or orthogonal
constructions do not supply the missing nonterminal symplectic class.
The new full quotient excludes all old stable images and proper lower
classes, independently of whether those classes were catalogued.
The original novelty rule excludes rank members of an already proved
construction; no such prior construction covers this Sp(5) source.
This conclusion uses the frozen public graph and stated scopes, without
any inference about unexamined private work.

Accordingly the Sp(5) seed is eligible for the discovery trial. The
growing symplectic pattern is counted as one candidate family; additional
ranks would not produce another family. Similarly the two orthogonal
tasks count the distinct transverse types established at common rank
below, not their two rank values. Their common-rank distinction is
unchanged by the permitted flavour, flag, representative, normalization
and homotopy identifications. Splitting a rank interval or changing a
probe basis is not used. These three types give exactly the required
two-series, three-family batch under the unchanged protocol.

## Two orthogonal types at each common rank

The whole dominant window is re-enumerated from all nonnegative ordered
charges of total defining dimension plus three. The counts and the first
common weight are:

| Defining dimension | Dominant charges | Zero eligible channels | One eligible channel | Two eligible channels | First common highest weight |
|---:|---:|---:|---:|---:|---|
| 50 | 261 | 249 | 3 | 9 | `(36,10,7)` |
| 82 | 645 | 569 | 8 | 68 | `(68,10,7)` |

For the ten cubic probes in the frozen order, the determinant quartic is
the first marker times the cubic monomial. Evaluating the two archived
linear functionals directly gives, for the selected probes `(2,1,0)` and
`(0,3,0)`, the same exact matrix at both ranks:

\[
\begin{pmatrix}-2/7&-3/14\\0&1/8\end{pmatrix},\qquad
\det=-\frac1{28},\qquad
\begin{pmatrix}-2/7&-3/14\\0&1/8\end{pmatrix}
\begin{pmatrix}-7/2&-6\\0&8\end{pmatrix}
=\begin{pmatrix}1&0\\0&1\end{pmatrix}.
\]

The full ten-probe tables are retained in the machine-readable review.
Both inverse columns are checked at each rank, even though the first
task selects the first column and the second task the second. This
establishes the simultaneous rank-two test in a common multiplicity
space; the two gauge dimensions are not being counted as two instances
of one channel. The absolute transverse rotation weights are one and
three, with squared-rotation eigenvalues one and nine. Simultaneous
transport of the flag and metric preserves them. The physical flavour
action on their common irreducible factor leaves its multiplicity space
unchanged. These facts, together with the common-rank identity pairing,
give the required inequivalence under the registered rules.

The direct functionals evaluate three coefficients of the determinant
quartic. They do not alter a native source cochain or discard a correction
direction. Their descent and full primitive exclusions remain the
mathematical inputs established in [SO.md](../transfer_20261212/SO.md),
[SYZYGIES.md](../orthogonal_multiplicity_20261212/SYZYGIES.md) and
[CONGRUENCE.md](../orthogonal_multiplicity_20261212/CONGRUENCE.md), with the
resolution interpretation checked in [the companion review](README.md).
In particular, arbitrary spectator edges and native derivatives of all
source identities are included. Even-even products have a nonempty
closed trace spectator. For two odd factors the third row has at most
five boxes, whereas the selected row has seven. Grouping products into
two factors includes every proper product. The old marker families at
this letter count have row spread at most ten; the selected spreads are
29 and 61. The prior first-relation and fifth-quartic families have
different letter counts. The same exclusions apply to the complete
joint lower span, not just listed lower examples.

### All allowed orthogonal pages

The archived highest-type construction is necessary here. This review
reads that construction as an existing proof input and does not execute
its flavour operation. Keeping every component of an untreated raw
source would require a new proof for the extra symmetry types; the
present review makes no such replacement or survival claim.

For the specified types, every positive incoming order requires a
negative dotted charge. The outgoing orders one through seven exhaust
the nonnegative charges; order eight has third scalar charge minus one.
The following tests cover the whole native target at each allowed order:

| Orders | Whole-target reason for zero induced obstruction |
|---|---|
| 2, 4, 6 | The reflection-even terminal letter count is odd, so the terminal quotient is zero. |
| 3, 5, 7 | The letter count is at most the defining dimension. There are at most half that dimension in trace factors, so distinct occupied-plane terms prove full Cartan injectivity. |
| 1 | The only even-row completion of the scalar target is `(36,10,6)` or `(68,10,6)`. The polarized auxiliary Pfaffian supplies every required top component. Subtracting the genuine finite identity leaves at most the available number of trace factors, where Cartan injectivity holds. |

The enumeration of the order-one completions allows every placement of
the two dotted boxes, including placements beyond the needed branching
rule. It still finds exactly the displayed shape and no fourth row.
The matching module is multiplicity free on even-row shapes. Its
three-scalar polynomial test supplies every shape with at most three
rows; labelled polarization and native signs supply the corresponding
graded components. Thus the finite-identity argument is for the full
required symmetry type, not merely the two detector entries.

Under the already stated master-equation, symmetry, multiplicative-page,
closed-graviton and pagewise-Cartan-image hypotheses, every positive
induced image has zero Cartan restriction. Injectivity gives zero for
each possible induced obstruction. This induction takes place in the
surviving classical target and includes all earlier homogeneous
corrections. No bare higher operator applied to one arbitrary
representative is substituted for the induced map.

## Symplectic primitive multiplicity and complete maps

The post-trial replay independently reconstructs the frozen review's
path contractions, native signs, full raising-equation kernels,
characters and recorded determinant entries. The scientific review
bytes exactly match the timed review, with SHA-256
`44d1fcd5b45be9fb1af106af5c4ec33b07e8fbf206739b62da3753d13cc19d25`.
The local shared-library hash differs from the historical binary hash;
the compiler and both source/review hashes are recorded explicitly.
This does not change the historical trial or its resource claim.

The existing independent reviewer uses a different path-insertion
algorithm, trace canonicalization, differential cuts and diagonal
substitution from the producer. It checks all 50 labelled ordered
splits, all 76 odd substitutions and native block orientations
`[1,1,-1,-1]`. It reconstructs the four full path domains with respectively
3,928, 7,218, 1,187 and 4,701 free recipes, yielding complete
raising-equation kernel dimensions 93, 115, 171 and 526. The new replay
uses this original independent implementation; it does not claim to be
a third implementation of its path kernel. An additional independent
generating-character calculation establishes the dimension 93 of the
whole boundary domain on which the separating functional must vanish.
The other retained maps need only the certified rank lower bounds.

The independent identity characters give incoming dimension 315, parent
dimension 69 and terminal dimension 14. The decisive minors are:

| Map | Minor size | Determinant modulo 1,000,003 |
|---|---:|---:|
| Parent identity boundaries | 49 | 747,121 |
| Parent differential | 14 | 117,564 |
| Parent differential and commuting coefficients | 19 | 88,173 |
| Incoming identity boundaries | 116 | 850,564 |
| Incoming differential and commuting coefficients | 199 | 149,555 |

These nonzero modular determinants certify rational rank lower bounds.
The character dimensions, rather than a modular dependency, give the
required upper bounds. In particular the differential minor has the
entire terminal dimension 14, so the retained observations detect the
full differential, including every omitted trace count.

The source has 135 explicitly recorded Pfaffian terms. Its integral
20-term functional vanishes on every column of the complete boundary
domain and pairs with the source as minus 792. All retained differential
and commuting equations vanish over the integers. The full-differential
rank and the trace-count argument in [SP.md](../transfer_20261212/SP.md)
then give the complete native equations. The stable derivative quotient
and its full primitive exclusions give the exact inequalities

\[
1\leq\text{parent primitive multiplicity}
\leq69-19-49=1,
\]

\[
0\leq\text{incoming multiplicity}\leq315-199-116=0.
\]

The first equality is for the entire specified highest multiplicity,
not every representation sharing its torus weight. The finite-colour
ideal has the complete Pfaffian-path presentation at the two relevant
lengths, including all higher-jet assignments and closed spectators.
Ordinary four-label polarization gives the diagram `(9,2,2,2)`; the
ordered two-external-parameter coefficient gives the native charge
`(9,2,2;1,1)` with every native jet slot and its sign retained. This is a
classical correspondence of the full multiplicity spaces; it does not
transport a quantum differential through an odd coordinate change.

Products, translations and other lower classes are excluded by the
full identity quotient and path-straightening proof in SP.md. The
argument includes lower cycles not previously catalogued. Stable
cohomology vanishes at odd total letter count. All possible one-excess
fortuitous predecessors vanish by straightening every path and reducing
every trace spectator; hence the full joint lower span is killed.

### All symplectic page freedom and novelty

The possible channels are exactly:

| Channel | Scalar-first charges | Letter count | Complete decision |
|---|---|---:|---|
| Incoming order 1 | `(10,3,3;0,0)` | 13 | Multiplicity at most `315−199−116=0`. |
| Outgoing order 1 | `(8,1,1;2,2)` | 13 | Stable odd-length acyclicity and absence of one-excess extra classes give zero finite target. |
| Outgoing order 2 | `(7,0,0;3,3)` | 12 | The full top count is 12; actual differentiated identities supply rank 4 and full cycle constraints rank 8, giving `12−4−8=0`. The remaining trace counts are Cartan detected. |

Incoming orders at least two and outgoing orders at least three have a
negative native charge. The second-target calculation uses all twelve
quadratic top terms and their required pair merges, with all permitted
single-trace translation images. Its rank identity accounts for the
entire top kernel using actual closed finite identities. This proves
finite Cartan injectivity, rather than assuming stable injectivity
survives finite specialization. Induction with the stated pagewise
Cartan-image theorem retains every earlier homogeneous correction and
proves all formal incoming and outgoing ranks zero.

The [frozen novelty review](../transfer_20261212/NOVELTY.md) distinguishes
the prior growing-charge ansatz from a proved family construction. The
Sp(2), Sp(3) and Sp(4) native instances are prior results and are not
recounted. The earlier public general manifest explicitly left existence
at Sp(5) open. The new trial constructs the rank-five identity and proves
the complete quotient and page decisions without transporting a lower
rank operator. This is eligible under the registered project-inventory
rule; the entire growing pattern is one family, so further rank members
do not constitute further independent discoveries. The claim concerns
that public inventory, not literature priority.

## Assessment

All three registered outputs pass their timed independent checks and
the additional direct review above. The two orthogonal channels are
separated in a common native quotient at each common rank, and the
symplectic primitive has exact multiplicity one in its specified type.
The complete permitted page and correction domains are covered under
the original formal hypotheses. The existing F-B07 award is supported;
this review earns no new point and supplies no positive higher
differential, full-level census, physical spectral calculation or
nonperturbative claim.
