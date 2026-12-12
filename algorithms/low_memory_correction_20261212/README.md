# L-C07 resource comparison

The complete level-30 odd $SU(3)$ R-007 solve uses the original $77639$ variables over the field of $1000033$ elements. The measured solve reconstructs $988116718$ coefficients of the original normalized stages and checks all 100 row and column hashes. The selected minor is $926115$, the rank is $50147$, and there are $77639-50147=27492$ free coordinates. The historical first-only and joint particular vectors and free-index vectors match byte for byte.

| Task | Reference peak bytes | New upper bound or peak bytes | Reference CPU | New CPU |
|---|---:|---:|---:|---:|
| SU(3), including native input generation | 7782006784 | 713457664 | 122733.06 s | 2083.459799931 s |
| G2, direct reference | 63520768 | 2359296 | 251755 µs | 3993 µs |
| G2, faster Python/FLINT control | 30457856 | 2310144 | 74716 µs | 4079 µs |

Each row satisfies $10\times\text{new memory}\leq\text{reference memory}$ and the CPU cap. The $SU(3)$ charge includes the entire rejected trial and the restart. The exceptional task uses the historical five-pair trials as frozen in the [registration](REGISTRATION.md) and revalidated here. The $SU(3)$ comparison is historical across different hardware. It establishes the resource inequalities without estimating a same-machine speedup. The separate focused-score fixed-work benchmarks do not enter these numbers.

## Original equations and certificates

The [derivation](METHOD.md) gives the full augmented rank upper bound, prime-integral specialization, independent lower bound, local Ward tests and exact integer bounds. The solver computes all variable polynomials and both signed inhomogeneous variations. It evaluates the $50147$ independent rows directly. The rank argument certifies all $50160$ redundant rows including their right-hand sides. It relies on the prior rational rank and existence theorem for this exact problem. The full selected data comprise $643186292$ entries on variable columns and $50147$ signed entries. The solver reads historical pivot indices and proposed ranks. Every normalized stage and each nonzero pivot determinant is recomputed. Historical solution arrays enter only after reconstruction, for equality checks.

The forward stages give an exact compact description of the entire affine solution. The back substitution tests the zero-free particular and two assignments with every free coordinate nonzero. This gives $3\cdot18003=54009$ zero residuals on the selected first-order rows and $3\cdot50147=150441$ on the selected joint rows. [Resource summary and digests](summary.json) · [All accepted invocations, determinants and chart witnesses](trial.json.gz.b64) · [Reviewer](review.py)

The deliberate interruption occurred after the first three stages. The controller closed its files, wrote the stop record and exited with status 75. A fresh process read the on-disk charts, reproduced their original hashes and storage digests, compared the three verification logs byte for byte, then computed the remaining 47 stages. The final archive agrees with the original uninterrupted result. The duplicate work and its memory are included.

## Measurement and controls

The [first attempt](rejected.json.gz.b64) is rejected. Its native generator retained whole source words in an unbounded cache. The worker used 779489280 bytes and the original controller-inclusive bound was 791416832 bytes. The [addendum](ADDENDUM.md) froze a fresh rebuild with bounded shape caches and separate source processes. No rejected output supplied the new solver. The failed code is [preserved](rejected_records.py).

The [historical comparison](https://github.com/lbotao399-stack/quantum-lifts-results/blob/65b036868ae6519dc291f2a1d9dd02ee98650314/algorithms/su3_coupled_rank_20261205/NATIVE_STAGES.md) used Apple M4 Pro, Darwin arm64. The checker verifies all 123 timing transcript hashes, adds their user and system times in decimal arithmetic, and compares the 378 original matrix records. The reported reference peak is the largest single-process high-water mark, from `su3-additional-second-7` in native input formation. It is a lower bound on aggregate residency. The CPU ledger includes earlier prefix work and additional source and dual checks. The native-map phase alone took 114704.11 seconds and also exceeds this trial's full CPU charge.

The retry ran on one logical CPU of an Intel Xeon Platinum 8573C under Linux x86-64, GCC 14.2.0, Python 3.12.16, NumPy 2.3.5 and python-flint 0.9.0. The NumPy ILP64 OpenBLAS library had SHA-256 `ee2039cf13a45e1e89f04d0cea9585657d93ffaa425594e1935161013fdf4e12`. The [meter](meter.py) uses `wait4` in sequential fresh invocations, records user and system times including waited descendants, Linux RSS in KiB, program arguments, affinity and source hashes, and includes the controller. The distributed receipts replace absolute paths by `$ROOT` and `$NUMPY_LIBS`. There is no concurrent solver worker. The compiled evaluation and reduction use a single thread. The initial log includes the controller, the worker and 2 MiB of overhead, with a second worker-sized allowance for GCC. The [reviewer](review.py) further increases the allowance. Compilation-only invocations allow twice the largest worker high-water mark for driver plus compiler or assembler. Links, including the combined native source build, allow four times the maximum for driver, collect2, linker and another helper. Add the Python controller and 32 MiB for shell orchestration. The largest measured worker high-water mark is 565329920 bytes. The conservative bound 713457664 bytes occurs at `source_compile`. CPU charges add one second per invocation for metering and 120 seconds in total for the shell and short helpers. The timed solution includes generation, compilation, elimination, checkpoint and certificate writes. Archival packaging and external review are outside the scientific solve.

The [G2 controls](https://github.com/lbotao399-stack/quantum-lifts-results/blob/7ea4af6b5b5eb9c03697defd141163959522082e/algorithms/bmn_level_census_20261205/TWO_IMPURITY.md) include all twelve two-impurity columns at levels $18,22,26,30$. Their table entries are minimum reference peak versus maximum native peak and median user plus system CPU over five pairs per comparison. [Independent checks](controls.py) authenticate the direct and Python/FLINT control records, all answer and certificate bytes, normal ranks, cohomology dimensions, highest weights, proper-product witnesses and nonzero minor fields. The original scientific replay remains the source for the underlying matrix recomputations. A separate [local correctness run](g2_replay.py) after the $SU(3)$ solve rebuilt all twelve columns from the frozen solver source and compared both output files byte for byte. Its [result](g2-replay.json) is independent of the historical timing comparisons.

## Reproduction

Use a full checkout with the [production inputs](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118) and the commits listed in [inputs.py](inputs.py). That script extracts only pinned inputs and verifies their digests before the native seed pickles are read. If the production commit is absent, fetch the historical branch `review/n4-lift-methods-20261118`. Run without Python optimization so the assertions remain enabled. The native kernel requires AVX-512 and the bundled NumPy ILP64 OpenBLAS ABI. Set `CORE` to one available CPU. Use a fresh working copy with 12 GiB of free disk. The first commands verify the distributed receipts without solving again.

~~~sh
repo=$(git rev-parse --show-toplevel)
scratch=$(mktemp -d)
cp -R "$repo/algorithms/low_memory_correction_20261212/." "$scratch/"
cd "$scratch"
export CORE=5
source ./env
python -B inputs.py "$repo"
python -B review.py
~~~

Recompute every stage and perform the intentional restart with these commands. `--replay` checks the local measurements against the same thresholds and charges the archived rejected CPU. Resource results may depend on the machine and compiler.

~~~sh
set -eu
bash driver.sh prep
bash driver.sh build
rc=0
bash driver.sh stop || rc=$?
test "$rc" = 75
bash driver.sh restart
bash driver.sh finish
python -B review.py --replay
taskset -c "$CORE" python -B g2_replay.py >local-g2.json
cmp local-g2.json g2-replay.json
~~~

The regenerated first and joint solution arrays are in `work/first_solve_compact` and `work/second_solve_compact`. For a different joint solution, provide a one-dimensional integer NPY array of 27492 residues ordered by `work/second_solve_compact/free_variables.npy`. Run `python -B query.py boundary.npy solution.npy` to produce the 77639 original coordinates in a new file and verify all selected equations.

## Additional all-coordinate audit

After sealing the registered solve and the G2 check, a separate verification regenerated the remaining 50160 evaluations from their native actions, including all 8595 rows of the final target. It concatenated those columns of each incident array with the independently evaluated prefix in original frame order. All **378** uneliminated matrices, comprising **1739328032** coefficients, and all **50** signed source arrays have the production SHA-256 digests. Direct multiplication of the full matrices by the particular and the two shifted solutions gives $3\cdot100307=300921$ zero residuals. This provides a direct check in every original coordinate, independent of the augmented-rank upper bound.

This follow-up is separate from the registered timing table. [Its raw receipts](audit.json.gz.b64) give an upper bound of 498032640 bytes and a CPU charge of 794.38542298 seconds, including a further 120 seconds for the controller and helpers. The combined peak bound is 713457664 bytes, the larger of the two serial bounds. The combined processor charge of 2877.845222911 seconds still meets the historical cap. [Audit summary](audit-summary.json)

~~~sh
python -B audit_review.py
bash audit.sh
python -B audit_review.py --replay
~~~
