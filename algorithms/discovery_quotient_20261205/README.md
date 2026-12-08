# Generic relative-image fortuitous discovery

This constructor accepts **Sp rank, native charges and length**, then
generates the complete classical fortuitous quotient without a supplied
candidate, relation, rank, evaluation frame, kernel or dual. Its method
does **not** assume that the stable complex is acyclic. The registered
control at length ten has **29 stable cohomology classes**, and the
algorithm still decides its fortuitous quotient exactly.

[Method and proof](PROOF.md) · [Registration](REGISTER.json) ·
[Complete panel receipt](PANEL.json) ·
[Independent acceptance review](INDEPENDENT_REVIEW.md) ·
[Independently checked cohomology sequence](OVERLAPPING_PANEL.md).

## Actual complete results

All four tasks have native dotted-first weight `(3,3,5,0,0)`. The columns
below are ranks over the rationals. The stable image means the actual
complete image of `Q0` on the stable source; the identity image is `Q0`
applied to the **entire** finite-rank identity kernel of that source.

| Group | Source length | Stable image rank | Finite image rank | Identity image rank | Fortuitous dimension |
|---|---:|---:|---:|---:|---:|
| Sp(3) | 8 | 1672 | 1607 | 65 | `1672-1607-65=0` |
| Sp(3) | 9 | 1198 | 1081 | 116 | `1198-1081-116=1` |
| Sp(3) | 10 | 228 | 186 | 42 | `228-186-42=0` |
| Sp(4) | 9 | 1198 | 1198 | 0 | `1198-1198-0=0` |

| Task | Complete stable source → target | Complete finite source → target |
|---|---|---|
| Sp(3), length 8 | 2624 → 2870 | 2559 → 2689 |
| Sp(3), length 9 | 2870 → 1455 | 2689 → 1281 |
| Sp(3), length 10 | 1455 → 228 | 1281 → 186 |
| Sp(4), length 9 | 2870 → 1455 | 2870 → 1451 |

The length-nine positive control is generated as a complete **1,815-term**
native trace representative with a **40-coordinate** separating functional
of exact pairing **1**. This recovers the known class. It is not announced
as a new primitive seed or a Pro-budget discovery.

## The algorithmic change

The former fixed-task route inferred parts of the finite cohomology from
stable acyclicity. The new route computes the complete quotient directly:

```text
(image(Q0 on the stable source) intersect outgoing finite identities)
    / Q0(all source finite identities).
```

The connecting-map proof identifies this space with finite cohomology
modulo the image of stable cohomology. The constructor performs these
steps from source definitions:

1. Compute complete finite and stable character dimensions. A proved
   zero source or zero outgoing identity space gives an exact no-fortuity
   result before matrix construction.
2. Generate every native source and outgoing highest-weight trace vector,
   including all allowed derivative distributions, and check completeness
   against the characters.
3. Apply the literal native `Q0` and compute its complete rational stable
   image rank with the exact sparse backend. No modular rank is silently
   promoted to a rational upper bound.
4. Construct complete finite native frames, reconstruct **all** source
   identities and certify their zeros in characteristic zero with the
   inherited explicit coefficient bounds and sufficient CRT modulus.
5. Construct the relative-image quotient, complete finite-closed
   representatives and rational separating functionals. The nonzero
   finite-image minor gives an upper bound; exact representatives and
   their dual pairings give the matching lower bound.

The integer/rational arithmetic and the native trace and Taylor
normalizations are unchanged. A convenient choice of one homogeneous
solution never replaces the complete identity-image quotient.

## The nonacyclic case is real

The three Sp(3) runs have literally identical complete bases where their
lengths overlap. Their independently checked adjacent maps give

```text
stable H9 = 2870 - 1672 - 1198 = 0;
finite H9 = 2689 - 1607 - 1081 = 1;

identity H10 = 174 - 116 - 42 = 16;
stable H10   = 1455 - 1198 - 228 = 29;
finite H10   = 1281 - 1081 - 186 = 14;
identity H11 = (228 - 186) - 42 - 0 = 0.
```

Every length-eleven basis vector has zero outgoing derivative; every
native letter has positive total charge and the total charge is eleven,
so there is no length-twelve space. The independent overlap checker also
tests all **228** length-eleven derivatives literally.

The exact cohomology sequence has dimensions

```text
0 -> 1 -> 16 -> 29 -> 14 -> 0,
```

with nonzero map ranks `1,15,14`. Thus **15 stable classes vanish under
finite-rank specialization**, and all **14 finite length-ten classes have
stable closed lifts**. Its fortuitous quotient is zero although its
ordinary cohomology is fourteen-dimensional. The identity cohomology at
length ten has dimension sixteen and is also not itself the fortuitous
quotient. These are exact consequences of the overlapping complete maps,
not assumptions used by the constructor.

The individual certificates deliberately leave ordinary cohomology
unspecified. `OVERLAPPING_PANEL_REVIEW.json` separately certifies the
ordinary cohomology and induced map ranks that become available only
after combining the adjacent packets.

## Domain and honest limits

The implemented input domain is `Sp(N)=USp(2N)`, `N>=3`, arbitrary native
dotted highest weight `(a,b)` with `a>=b>=0`, single-flavour highest weight
`(m,0,0)`, and every admissible length. All native jets in those precise
charges remain included. Mixed-flavour weights are explicitly rejected
until the coupled fermion-degree implementation is complete. This is
not a claim that the full mixed-flavour search problem has been solved.

The successful validation panel is the four prospectively registered
tasks above. A new allowed input can still exhaust a resource limit or
encounter an unsupported boundary; failure remains an unknown result.
The current native evaluation backend supports fermion degree at most
nine, at most fourteen Grassmann frame generators, and at most 255
distinct letter labels, with signed 64-bit integer input arrays. The
frame parameter is not the source length: the ordinary frame construction
uses one more Grassmann generator than its fermion degree. Native frame
completion has a finite 32-attempt retry bound; exact rank elimination
has a 4,096-bit intermediate-coefficient guard. These implementation
limits must not be confused with an unrestricted theorem of numerical
completion for arbitrarily large charges.
Only a completed certificate with its exact upper and lower bounds is
accepted. No full physical level census, proper-product/descendant
quotient, quantum differential, physical protection or novelty claim is
inferred. The scoring ledger is unchanged.

## Independent reconstruction

The independent reviewer reconstructs complete native matrix/exterior
frame entries with the historical evaluation implementation, checks the
literal raising equations and every source derivative, reconstructs the
dimensions with literal rim-strip characters, and recomputes stable and
identity image ranks with independently found support components and
FLINT rational linear algebra. It checks original integer minors, every
bounded-CRT zero, and all representative/detector pairings.

The exact sparse rank constructor is not reused to establish its own
rational ranks. Shared mathematical inputs are the native letters,
finite-colour matrix representation, character theory and `Q0` rules;
the decisive rank and differential checks have separate implementations.
`PANEL.json` authenticates each successful independent receipt, all
constructor output hashes, and the literal equalities of adjacent bases.

All four independent replays pass. Together they reconstruct
**36,267,899 native frame coordinates**, check **9,819 complete literal
source derivatives**, and certify **2,854,551 bounded-CRT zero
coordinates**. The positive representative's complete dual pairing is
`[1]`; each negative quotient has an empty representative list.

The first two reviews used the original independent checker. Its exact
source is preserved as `source_snapshots/independent_review_initial.py`.
Their later guard supplements check distinct CRT primes, provenance and
certificate consistency without pretending to be another complete
mathematical replay. The current checker authenticates old executed
producer sources against their archived bytes whenever the live guarded
source differs.

## Bounded execution and preserved failure

The initial Sp(4) run reached a full-rank finite image, hence an empty
relation kernel. An inherited helper converted a zero-row matrix into a
zero-by-zero matrix and stopped on an incompatible multiplication shape.
The failed run, log, source pins and unknown result are retained in
[`failures/sp4-y9-initial`](failures/sp4-y9-initial).

The repaired constructor recognizes that a finite-image minor saturating
the complete rational stable image proves injectivity on that image. It
then supplies the exact empty kernel without calling the incompatible
helper. A completely fresh Sp(4) run obtains `1198-1198-0=0`.

The failed wrapper also detected the addition of an unused independent
review script under its broad source manifest. A separate source audit
shows that **every originally pinned producer file was unchanged**. The
failed receipt is preserved as written, including that flag.

The guarded version caps reconstruction at sixteen primes and reports
an unknown result if the bound is exhausted. The serial panel wrapper has
a **1,200-second process-group timeout** per task, followed by termination
and a five-second grace before a forced kill. Thus child evaluators and
compilers are bounded together. A meaningful timeout control starts a
child that deliberately ignores termination; the wrapper escalates and
records its actual exit code `-9`. See `TIMEOUT_CONTROL.json`.

For arbitrary new direct calls to `solve.py`, use a caller-enforced
resource limit as well. The current resource guards guarantee an honest
unknown outcome on a stop; they do not guarantee that every future
charge completes within the budget.

## Provenance and observed resources

Sp(3) lengths eight and nine and the successful Sp(4) retry ran through
the start/end source-pinned wrapper. Sp(3) length ten ran through a direct
root invocation. Its actual constructor-end pins, internal timing and
log are retained; there is **no invented initial wrapper or timing
receipt** for that run.

All original executed sources are preserved in
`source_snapshots/executed_initial_sources.tar.gz` (125 source files).
The successful guarded retry has its separate
`source_snapshots/executed_guarded_sources.tar.gz` (126 source files).
Every file is authenticated against the actual execution receipts.
Compiled binaries are excluded; the source rebuilds them.

| Successful constructor | Internal wall time (ns) | Parent CPU time (ns) | Peak parent RSS (KiB) |
|---|---:|---:|---:|
| Sp(3), length 8 | 108,447,030,683 | 95,162,963,233 | 595,780 |
| Sp(3), length 9 | 159,698,912,830 | 140,528,365,003 | 605,472 |
| Sp(3), length 10 | 73,273,390,214 | 58,139,800,020 | 226,384 |
| Sp(4), length 9, guarded retry | 102,759,839,184 | 94,877,890,631 | 457,760 |

These internal parent times do not include all child CPU time. Each
constructor receipt separately records child CPU seconds, and each
independent replay has its own timing and peak RSS. `PANEL.json` retains
those values without presenting them as a performance median, a
whole-panel enclosing timer, or a Pro-budget trial. The failed initial
Sp(4) attempt remains part of the development history.

## Reproduction

Python, NumPy, SciPy, python-flint and a C++17 compiler are required, with
the native public source tree available. Start fresh constructors in
empty work directories. From the repository root:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -B algorithms/discovery_quotient_20261205/run_panel.py --tasks sp3-y8 sp3-y9 sp3-y10 sp4-y9 --workroot /tmp/new-complete-quotient-panel --timeout-seconds 1200
```

The `--resume` option accepts only completed outputs whose source hashes,
constructor receipt and every certified output hash match. It does not
overwrite an interrupted task or pass an archived answer to a fresh
constructor.

Replay a published packet with the current independent checker:

```sh
python -B algorithms/discovery_quotient_20261205/independent_review.py --workdir algorithms/discovery_quotient_20261205/certificates/sp3-y9 --output /tmp/sp3-y9-independent-replay.json
python -B algorithms/discovery_quotient_20261205/independent_review.py --workdir algorithms/discovery_quotient_20261205/certificates/sp4-y9 --source-snapshot algorithms/discovery_quotient_20261205/source_snapshots/executed_guarded_sources.json --output /tmp/sp4-y9-independent-replay.json
python -B algorithms/discovery_quotient_20261205/review_overlap.py --packet-root algorithms/discovery_quotient_20261205/certificates --output /tmp/overlapping-panel-replay.json
python -B algorithms/discovery_quotient_20261205/assemble_panel.py
```

The archived original producer can be extracted into an isolated checkout
when byte-identical code provenance is required. Fresh runs of the current
guarded implementation should reproduce the exact scientific dimensions
and pairings; observed timings and file hashes containing timing fields
naturally vary.
