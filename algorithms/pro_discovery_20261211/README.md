# Generic native discovery preparation

**Current status, 2026-12-11:** the first prospectively disclosed trial is
[archived as interrupted](trials/2026-12-11-01/FAILURE.md), with zero F-B06
credit. Its completed exact screen gives a limited
[cohomology-existence corollary](trials/2026-12-11-01/SCREEN_RESULT.md).
No explicit representative, primitive-family certificate or complete lift
decision was produced.

This directory prepares an unseeded, complete-native pure-dotted discovery
trial for unchanged gate **F-B06**. It awards **zero points**. At the
immutable generic-source freeze, no fresh task had been selected; the
preparation description below records that stage. The earlier discussed
five-colour task is explicitly exposed in `EXPOSURES.json` and cannot
receive a new held-out clock.

## Exact mathematical construction

`characters.py` computes every ordinary dotted charge, both conjugation
parities and every native length in the disclosed finite window. The colour
calculation is independently reproduced by symmetric-group alternants. The
implementation accepts every `SU(N)` with `N>=3`; lengths through thirty
are supported subject to checked exact-integer bounds. Its registered
complete degree windows end at twenty-nine.

`native_pure.py` implements the full relative pure-dotted trace algebra in
the published divided-jet conventions. It retains every proper ordered
letter splitting, graded cyclic sign, multitrace sign and trace term.
It neither imports nor applies a symmetry-selection idempotent.

For a target frame, `symmetry_kernel.py` first saturates the complete stable
rotation-highest-weight space against **both** exact conjugation characters.
It forms the literal conjugation-plus-identity equations on that full space
and solves their rational kernel. Every full native trace residual is
checked. Exact finite matrix-entry coefficients then give a nonsingular
minor whose order equals the independently known **complete** finite
dimension. Thus the retained coefficient functionals are injective on the
whole native target; equality of their values is an exact identity, with
every finite-colour relation retained.

Discovery uses unmodified raw invariant contractions. A raw vector is
admitted only when it already satisfies the literal symmetry equations.
No symmetry operator changes that vector. The search supplies no
representative, relation matrix, image rank, expected dimension or answer.
Rational dependencies in the complete target frame yield a closed native
trace and its entire nonzero Cartan polynomial.

`lower_cartan.py` covers every possible proper negative factor. It solves
the full outgoing cycle kernel when needed; it does not assume that
Cartan-invisible cohomology vanishes. The exact factorization checks every
source column and every rational relation. The uniform stable theorem
also proves vanishing whenever the complete outgoing specialization is
injective. Both conjugation parities of product factors and every dotted
derivative mode are accounted for in the exhaustive domain proof.

The same Cartan polynomial must annihilate boundaries, the whole stable
image, every proper product, both entire translation-parent spaces, and
every accepted family contribution. Any unresolved contribution stops
acceptance. `registry-review.json` classifies all **247** baseline claims
and all **189** current evidence entries in **436** explicit rules. The
exhaustive generic family comparison is restricted to `SU(N)` with `N>=5`;
smaller-rank intersections remain unresolved.

The formal lift decision keeps the unchanged hypotheses of
`CARTAN_IMAGE_THEOREM.md`. Every positive outgoing order has negative
flavour degrees. Every admissible incoming source is listed, and all later
orders are excluded by a negative dotted degree. The pagewise theorem
annihilates the complete incoming image, including all homogeneous
correction freedom. This is a formal perturbative statement; it is not a
physical-operator or instanton assertion.

## Independent decisive checks

`pure_trace_edges.cpp` reconstructs exact coefficients by matching colour
edges and recovering their complete cyclic/Koszul signs. It does not build
a table indexed by all permutations of the native length. The separate
production backend multiplies native traceless matrix entries directly.
The independent reviewer reproduces every integer entry of the complete
target frame, both determinant residues, the literal differential, native
nilpotence and the full Cartan polynomial using ordinary sorted exterior
coordinates.

`review_lower.py` independently checks every proper-factor block and the
complete domain. Wrong charges, lengths, colours, finite dimensions,
rational relations, source columns or parent bounds are rejected.

## Final exposed controls

All controls are preparation, with no discovery-gate claim.

| Control | Exact result |
|---|---|
| Independent polynomial backends on previously declared profiles | `29170` equal integer coefficients |
| Known four-colour target at dotted weight `(6,6)`, length `10` | Stable dimension `609`, finite dimension `302` |
| Final complete frame replay | `609*302=183918` equal integer coordinates |
| Unmodified raw-contraction rediscovery of the known class | `70266` trials, `249` independent outgoing images |
| Final rational known class | `5373` native trace terms, `7468` literal derivative terms, `24` nonzero Cartan coefficients |
| Complete lower control at four colours, weight `(4,4)`, length `5` | Stable/finite source `20/19`, stable/finite target `23/22`, outgoing rank `14`, full formal cycle-kernel dimension `20-14=6`, zero Cartan image on all six directions |
| Final source-only envelope control | Accepted, no blocked input, `0.6134259999999999` worker CPU seconds, `75722752` bytes aggregate RSS upper bound |

The final complete ABI replay took `32564578604` wall nanoseconds and
`14554215110` processor nanoseconds, with peak process RSS `524292` KiB.
It used the exact same two shared libraries as the frozen source build:

- `trace_coefficients_native.so`:
  `9e44fcd655953382a734ddb0c1df6efe9ee73c90976a4c2f8881c5db901c7a81`
- `pure_trace_edges.so`:
  `64a94583cf80124b236cd7b031d456fdf55b199500f54ef8d03b2320d3de692a`

`controls/MANIFEST.json` authenticates the compressed full frames, complete
cycles, review receipts and resource controls. The superseded initial
control that used the inherited parity-selection routine is retained and
labelled as non-scoring. The first envelope control was blocked because
the installed Python package directory had not been declared. Its receipt
and exact refusal are retained. After the installed dependency root and
version/module hashes were declared, the source-only control passed.

## Source freeze and permanent resource clock

`prepare_source.py` copies only the thirty explicitly allowed source,
proof, registry and compiled-library files. It copies no control frame,
archived cycle, sampled rank, expected answer or private material. The
generic libraries are compiled before task disclosure. Runtime code
refuses compilation inside the resource envelope. `SOURCE_MANIFEST.json`
records all permitted source/library hashes and installed dependency
versions. Its SHA-256 is
`006a79b90c1067a664993c7733e680855ed9e48a44ffcd5e26b532d72786fb23`.

The prepared source-only tree is `/tmp/quantum-pro-generic-freeze-v3`.
After its immutable public source commit exists, the execution sequence is:

1. Start `resource_envelope.py` on the source-only manifest, with the exact
   public generic-source commit. This starts the permanent `3600` second
   clock before a fresh task is disclosed.
2. Run `disclose_task.py` as the first authenticated stage. It receives only
   colour count and the complete degree interval. It writes immutable
   `TASK.json` under its authorized artifact root and rejects the explicitly
   exposed proposed task and known mathematical controls.
3. Publish those exact task bytes prospectively. Publication time remains
   inside the same clock.
4. Run `run_trial.py` on the authenticated task artifact. Its single worker
   performs the full screen, every candidate attempt, every producer and
   every decisive reviewer without external mathematical input.
5. Finish the original resource envelope and review the complete
   mathematical, exposure and resource receipts. A mathematical output
   alone does not award F-B06.

The wrapper fixes four affinity cores. The controller has a `1` GiB hard
address-space cap and the worker a `15` GiB cap, whose sum is the complete
`16` GiB memory allowance. CPU accounting includes controller and worker;
the total allowance is `14400` processor seconds. The entire workspace has
a `10` GiB disk allowance. Worker process creation, exec, network input and
resource-limit changes are forbidden by seccomp and the input audit.

The controller monitors every `0.5` seconds, terminates the worker before
its reserved controller CPU allowance is exhausted, and sets a parent-death
`SIGKILL`. Thus an unexpected controller failure cannot leave an orphan
mathematical worker. All failed and unresolved attempts remain in the
same authenticated workspace; the clock is never restarted.

The discovery program records `score_claim: 0`. Acceptance requires the
unchanged F-B06 gate, independent publication/exposure checks, and the
completed resource envelope.
