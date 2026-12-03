# Complete native solver for the frozen three-task panel

This release develops the unchanged **F-B03** task: one entry point taking
group, complete native charges and requested output, generating the entire
scientific certificate without a supplied task-specific answer.

The prospective task registration was published before the new complete
runs at commit `56ea74f238757e8cd3126c2ea1393026aebd4ec1`.
The starting main commit was `4f6206a2e6a214ad55ce36ecc694696fdc956117`,
with unified score 50/100. The scoring policy and all scientific tests are
unchanged. Acceptance is recorded in the independent review and unified
ledger, not inferred from a script's success flag.

During this work, concurrent main commit
`2a7be65b0a6a6984c15b8f62ede9a0196fb81e9a` accepted F-B03 using a separate
complete implementation and raised the repository score to 51/100. This
release supplies additional independently verified construction and complete
clean-run evidence for that same gate. It earns **zero marginal points**;
F-B03 is counted once. The requested 55-point target remains incomplete.

## One input contract

`solver.solve(group, charges, requested_output, empty_workdir)` is the
common entry. `TASKS.json` gives the complete supported inputs. Unsupported
charge/output tuples fail explicitly. A larger or different native sector
is never replaced by a reduced test.

```python
import json
import sys
from pathlib import Path

sys.path.insert(0, "algorithms/native_solver_20261204")
from solver import solve

tasks = json.loads(Path("algorithms/native_solver_20261204/TASKS.json").read_text())["tasks"]
for task in tasks:
    solve(task["group"], task["charges"], task["requested_output"],
          Path("/tmp/complete-native-panel") / task["id"], workers=2)
```

Python 3.12, NumPy, SciPy, python-flint, and a C++17 compiler are used.
The pinned public source Git objects must be available. The input preparer
authenticates the public source archive and installs code files only;
all archived JSON/gzip/pickle answers are excluded from the input tree.
The code paths and their input hashes remain inspectable.

| Task | Required complete output | Native result |
|---|---|---|
| Sp3, level 28 | Complete finite fortuity quotient, generated closed representative and exact detector | 2689 − 1607 − 1081 = 1 |
| SU3, level 30 | Complete classical/proper-product quotient, every finite relation, generated representative and dual | 1896 − 825 − 1037 = 34; 34 − 33 = 1 |
| SO11, level 36 | Full source/correction construction, every lower-page/homogeneous freedom and exact third differential | d3 = 8640 in the original native normalization |

These values were known before this release. Recovering them supplies a
complete reusable solver, not a new primitive family or new physical lift.

## Sp3

The formal dimensions are 2624, 2870, 1455, and native dimensions 2559, 2689, 1281.
The entire stable middle complex is acyclic. All 181 finite source
identities are reconstructed and certified exactly. Elimination generates
a 3180-term representative and a 40-coordinate detector with pairing 1.
The independent verifier checks all formal maps, raising equations,
complete native frames and bounded-CRT identities.

[Exact method](sp3_method.md) · [Results and reproducible packet](sp3_results.md)

## SU3

All complete lengths 6/7/8, 9038 finite-colour relations and both native maps
are generated. The driver regenerates all 114 proper-factor matrices,
and constructs every proper-product recipe used by the quotient.

The complete 34-dimensional cohomology is proved injective on the Cartan
by a fresh integer minor. This eliminates opposite-parity product channels;
it is necessary in addition to the 114 selected factor matrices. A second
algorithm reconstructs all 1156 entries of that minor. Independent native
evaluation also reconstructs all 873523 entries of the 54 finite frames,
and the full operator derivative and dual pairings are checked separately.

[Complete calculation and proof](SU3_METHOD.md)

## SO11

The normalized Pfaffian formula is an explicit mathematical input; no
expanded source or correction is supplied. A tensor-natural reversal
homotopy defines an executable coefficient oracle for the source and all
corrections. The whole commuting quotient, both adjoints, all 56 correction
relations and the complete 29-dimensional lower-page relation space are
generated. Exact equivariance reconstructs all 257 first-action coordinates
from an injective 10-coordinate invariant frame. All homogeneous corrections
remain included in the adjoint identities.

The independent implementation regenerates the complete decisive source
contraction and all required lower-page data. The source coefficient 8640
is computed; it is never a forced normalization or an input.

[Method and conventions](SO11_METHOD.md) · [SO11 task](SO11_README.md)

## Retained rejected directions and unearned gates

The original Sp4 rank-persistence proof already provides a rank-independent
algorithm for the fixed Sp omega quotient. The existing SU stable-complex
code together with trace injectivity likewise supplies an applicable
original stable-rank route. Neither proposed shortcut establishes the
vanishing work ratio required by F-B08. Both are explicitly rejected with
zero credit in `superseding-scope-audit.json`.

No three- or five-pair formal performance campaign has demonstrated the
required tenfold reduction. Development timings are retained as correctness
observations and are not scored as F-B04 or L-C06.

The F4 proposal identifies the full 10007 → 3720 → 704 native obligation and
the prohibited historical colour-selection route. It is not a completed
F4 basis and receives zero credit. The Sp4 novelty audit is prospective
inventory work, not a discovered seed. No new Sp4 sector computation is
reported in this release.

## Verification boundary

All reconstruction runs begin in empty directories. Archived representatives,
ranks, kernels, finite relation matrices, selected pivots and duals are not
algorithm inputs. The complete retained artifacts, source pins and independent
review distinguish native reconstruction from verification of a saved packet.
Correctness receipts are not performance medians or Pro-budget discovery trials.

`certificates/sp3` and `certificates/su3` contain complete compressed packets,
per-file SHA256 manifests and readable receipt copies. Each archive preserves
the original run-relative paths. For example, extract the SU3 archive into
an empty directory and pass its `native/certificate` subdirectory to the
verifiers listed in [SU3_METHOD.md](SU3_METHOD.md). Construction reruns use
the common entry above and do not read these answer packets.
`certificates/so11` contains the complete final packet directly, its manifest,
the successful shared-entry receipt and both independent checker histories.

The SU3 code pins were captured after its successful clean run, with this
limitation explicitly recorded in `certificates/su3/SOURCE_PINS.json`.
They are not represented as a start-of-run snapshot. Its executed receipt
does contain hashes of every certificate and verification output. The SO11
entry additionally enforces identical production and verifier source hashes
at the beginning and end of its accepted run.

The full physical identification of a formal page differential remains subject
to the existing channel-specific comparison assumptions. This release changes
neither those assumptions nor the supercharge/trace normalization.
