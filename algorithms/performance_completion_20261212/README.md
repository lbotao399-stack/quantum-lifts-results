# Independent audit of the archived performance results

Evidence reviewed: `ee4585bc41bc4fd8e2e06567b2e6139b019ab47a`, the head of
the existing December 12 research branch at the start of this review. This
review changes no scientific test, point weight, computing limit or ledger
status. It awards no additional point for repeating an already recorded check.

## Finding

The archived evidence supports the unchanged **F-B04**, **F-B05** and
**L-C07** resource tests, with the mathematical scope and limitations below.
The three fixed-panel tasks are all present; the legacy two-task CPU test is
not substituted for that panel. The complete SU3 correction workload is not
replaced by its last elimination stage or by a small source profile.

The original implementations explicitly use mathematical projectors. This
review reads their existing outputs and recomputes arithmetic and exact
contractions. It executes no projector, native solver, or timing experiment.
Consequently it supplies **no projection-free performance measurement**. A
replacement that imposes full native symmetry equations directly must obtain
its own complete certificates and fresh registered timings. None of the
historical timings can be transferred to a changed method.

## Fixed-panel CPU and memory comparisons

The original packet authenticator passed with exit status zero. It checks all
33 successful execution receipts, exact source locks and the one-file source
supplement, certificate and log digests, complete reference postconditions,
the retained failures, and the disjoint recorded CPU intervals. Thirty runs
enter the accepted comparison: three repetitions of each of seven original
implementations and three candidates. The earlier three-run SO11 candidate
remains recorded and is excluded because it failed the stricter memory screen.

The separate [audit.py](audit.py) reads the compressed raw archive without
importing the original accountant or its arithmetic. It checks receipt,
inventory and log consistency, reproduces the medians and conservative memory
bounds, and obtains the following exact inequalities.

| Task | 100 times candidate CPU, ns | Fastest reference median CPU, ns | 10 times candidate peak, bytes | Smallest reference lower bound, bytes |
|---|---:|---:|---:|---:|
| Sp3 | 72040300000 | 409140316000 | 181166080 | 1337929728 |
| SU3 | 208875800000 | 230469109000 | 275701760 | 1213861888 |
| SO11 | 365975200000 | 901701123000 | 212664320 | 246779904 |

Every left entry is at most the corresponding right entry. These satisfy
the stronger F-B05 inequalities, and therefore also the F-B04 inequalities.
The CPU comparison uses the fastest completed reference median for each
task. The memory comparison uses an observed individual reference process
as a lower bound on simultaneous reference residency and a one-process
candidate's kernel high-water mark as an upper bound. It never sums peaks
from different times or different processes to inflate a reference peak.

The independent external measurement wrapper is fixed across the panel;
the measured process tree encloses the complete scientific driver, including
native input construction, relations, elimination, output, and decisive
verification. Candidate compilation translates generic code before the
repetitions and performs no mathematical table generation. Charge-dependent
tables are constructed inside each fresh timed process. These are the
counter boundaries in the original prospective registration, not newly
chosen exclusions.

## Mathematical completeness of the fixed panel

The Sp3 packet generates the full finite and stable sectors at the requested
charges, including adjacent lengths needed for upper bounds. Its two stable
rank bounds sum to the complete middle dimension:

\[
1672+1198=2870.
\]

The finite relation and joint outgoing/Cartan bounds establish the exact finite
quotient

\[
2689-1607-1081=1.
\]

This is the entire requested fortuity quotient, not an isolated selected
cycle. The full determinant expression for the cycle and separating functional
is specified by native words, rational coordinate recipes, and ordered minors.

The SU3 task includes all 240 raw proper-factor parity assignments. Empty
chain pairs and zero cohomology factors are disposed of by explicit dimension
and rank bounds; the 26 productive pairs saturate their exact closed-product
lower bounds. The resulting dimensions are

\[
1896-825-1037=34,\qquad 176-143=33,\qquad 34-33=1.
\]

The finite identity construction uses characteristic-zero dimension bounds
with nonzero modular minors of genuine rational evaluation functionals. A
sampled zero is not used as an upper-bound proof. The recorded independent
operation recomputes the decisive native split columns with explicit orbit
signs and checks transposed determinants. It shares the complete basis and
coordinate recipes; it is not a second independent derivation of every
preparatory frame. This limitation is explicit in the original proof.

For SO11, the full first-image relations and all homogeneous correction
freedom are certified by the existing complete finite-ideal and uniform
theorems. The current review freshly executes the archived independent
subidentity checker: all 14448 rational relation/score entries, all 257 first
coordinates and all 1841 orbit rows pass. The separate new audit independently
sums those orbit rows and checks

\[
-17280+25920=8640.
\]

This verifies the archived third-differential calculation. It supplies no
second- or fourth-differential certificate and no new perturbative loop claim.
The whole-chain singlet construction remains an explicit historical input;
it has not been deleted or relabelled as projection-free.

## Complete correction-memory test

Both original receipt checkers, `review.py` and `audit_review.py`, passed with
exit status zero after authenticating their 116 original manifest files and
ten additional pinned public inputs. Only the checkers were run. The native
input generator and elimination were not rerun.

The independent new audit reconstructs the following counts directly from
the raw logs of 340 invocations:

\[
77639-50147=27492,\qquad 100307-50147=50160.
\]

There are 988116718 normalized chart entries; the selected original minor
has residue 926115 modulo 1000033. All 378 original matrices, containing
1739328032 coefficients, were regenerated in the archived all-coordinate
follow-up. Its direct original-equation tests record

\[
3\cdot100307=300921
\]

zero residuals. The three chosen vectors are controls, not a substitute for
all 27492 free coefficients: the invertible triangular charts, verified in
every recorded entry against the complete baseline, specify the entire
affine solution for arbitrary free inputs. The archived augmented-rank
theorem also includes the inhomogeneous source, so its redundant-row argument
does not assume that an unknown solution has denominators invertible at the
selected prime.

The deliberate interruption after three verified stages, the byte-identical
restart checks, and the subsequent 47 stages are retained. Rejected CPU,
restart CPU, compilation, source formation, certificate writes and the later
all-coordinate audit are included. The accepted and later audit phases are
serial, so their larger whole-tree bound governs:

\[
10\cdot713457664=7134576640\le7782006784.
\]

The archived combined charge is 2877845222911 ns. Independently adding the
decimal `wait4` values with upward rounding gives the slightly stronger bound
2877845223003 ns; the 92 ns difference is only conversion of the recorded
decimal counters. Both are below the historical 122733060000000 ns cap.

The exceptional half is the existing complete twelve-column G2 workload.
The original native and independent faster-reference comparisons are both
retained. Their tenfold peak-memory inequalities are

\[
10\cdot2359296=23592960\le63520768,
\]

\[
10\cdot2310144=23101440\le30457856.
\]

The SU3 memory comparison is explicitly historical across Apple M4 Pro and
Intel Xeon machines. The unchanged L-C07 acceptance text does not require
same-machine timings, unlike F-B04. It therefore supports its stated
observed resource inequalities but not a same-machine speedup or a
hardware-independent complexity claim. The old comparison is not used in
the fixed-panel CPU test.

## Reproduce this review

From the repository root:

```sh
python -B algorithms/full_panel_evidence_20261212/check.py
python -B algorithms/performance_completion_20261212/audit.py \
  --output /tmp/independent-performance-review.json
```

The correction checker staging instructions remain in the original
`low_memory_correction_20261212/README.md`. Its `inputs.py` retrieves only the
explicitly pinned public input paths. Run `review.py` and `audit_review.py`
there; do not run `driver.sh` for this read-only review.

[review.json](review.json) is the independently recomputed result. The
current score must still be calculated from the one canonical ledger.
