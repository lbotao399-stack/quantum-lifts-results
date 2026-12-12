# Complete cold performance panel

The three fixed problems meet both F-B04 and F-B05 in the same set of 30 successful runs used for comparison. Three additional successful runs of the earlier SO11 candidate are disclosed separately. Seven original implementations and three candidates each ran three times. The counter records in [results.json](results.json) retain integer nanoseconds, bytes and exact rational factors. This evidence records the two performance tests only.

## Measured comparisons

All CPU entries below are whole process-tree medians in nanoseconds. Reference CPU is the smallest median among eligible implementations. Reference memory is a conservative lower bound in bytes using the smallest individual peak observation across **all** completed reference trials for the task. Candidate memory is the maximum single-process kernel high water in bytes.

| Task | Fastest reference CPU | Candidate CPU | 100 × candidate CPU | Reference memory lower bound | Candidate memory upper bound | 10 × candidate memory |
|---|---:|---:|---:|---:|---:|---:|
| Sp3 | 409140316000 | 720403000 | 72040300000 | 1337929728 | 18116608 | 181166080 |
| SU3 | 230469109000 | 2088758000 | 208875800000 | 1213861888 | 27570176 | 275701760 |
| SO11 | 901701123000 | 3659752000 | 365975200000 | 246779904 | 21266432 | 212664320 |

The stronger inequalities hold row by row. The next table gives all measured CPU times in nanoseconds, in the original replicate order. There is no choice of a best trial.

| Task | Implementation | Trial 1 | Trial 2 | Trial 3 | Median |
|---|---|---:|---:|---:|---:|
| Sp3 | reusable | 457778243000 | 741035307000 | 682112669000 | 682112669000 |
| Sp3 | native | 409140316000 | 417689609000 | 238962572000 | 409140316000 |
| Sp3 | candidate | 694520000 | 720403000 | 760499000 | 720403000 |
| SU3 | reusable | 1078875454000 | 909398690000 | 899236270000 | 909398690000 |
| SU3 | native | 337409503000 | 230469109000 | 226518133000 | 230469109000 |
| SU3 | candidate | 2232532000 | 2081996000 | 2088758000 | 2088758000 |
| SO11 | reusable | 3256631454000 | 2919932718000 | 3013841186000 | 3013841186000 |
| SO11 | native | 901701123000 | 503279701000 | 908887687000 | 901701123000 |
| SO11 | structural | 1120090616000 | 1559477690000 | 1808655020000 | 1559477690000 |
| SO11 | candidate | 3733403000 | 3470341000 | 3659752000 | 3659752000 |

## Inputs and scientific receipts

The [prospective registration](../full_panel_timing_20261212/README.md) at commit 3c6d074f2d83e5ce5179d6584be7b3325a368a69 fixes the charges, original implementations, mathematical postconditions, hardware, counters and repetition rule. The [structural input supplement](../structural_lock_20261212/README.md) at fa2be7494cdc84718112a6dda27707b154bec425 supplies one missing original proof file to that competitor. The stopwatch, verifier, solver code, input charges and thresholds are unchanged. The same release pair is used for both performance tests. Sp3 uses candidate source d9467687c26d1f970eac3e4b2d5bdad19cbc32b2. SU3 uses its supplementary implementation 8217d90175cbc1ac6badedb50161ec872f230aa1.

| Key | Task and driver | Independent scientific checks |
|---|---|---|
| A1proof to A3proof | SO11 structural | Original finite coefficients, complete action, independent contraction and seven corruptions |
| B | SU3 reusable | Proper channels, exact relation and independent polynomial checks |
| C | SO11 reusable | All 181596 direct first parents checked against the independently generated trace, full correction and terminal image |
| D | SO11 native | Independent invariant and contraction review |
| E | Sp3 reusable | Autonomous extraction and independent integer closure and pairing |
| F | Sp3 native | Full finite identities and independent dual replay |
| G | SU3 native | Complete polynomial, proper-factor and frame checks |
| Q | SO11 earlier candidate | [Original solver and independent verification](../quick_orthogonal_20261212/evidence/README.md) |
| R | SO11 selected candidate | [Packed representation, full correction and independent orbit audit](../packed_orthogonal_20261212/README.md) |
| S | Sp3 candidate | [Native trace cycle, Cartan obstruction and determinant replay](../jet_minors_20261212/PROOF.md) |
| U | SU3 candidate | [All 240 parity assignments, proper quotient, generator and independent determinant replay](../jet_minors_20261212/su_acceleration/README.md) |

A key with digit 1, 2 or 3 selects the corresponding trial. The Sp3 and SU3 [certificate archive](../jet_minors_20261212/evidence/README.md) and SO11 evidence each store one copy of the byte-identical scientific outputs. Each invocation has a separate result with its own stage timings. Generic code compilation for the candidates used the documented compiler before the first registered repetition. The programs performed all charge-specific construction, finite identities, elimination, output and scientific checks inside the measured process. In the SU3 trials the supplementary implementation was frozen before any candidate repetition. The development comparisons were never counted.

## SO11 memory and the earlier attempt

The Q runs at 99bcc05862be86be7ddf4900fce6cd11fdb02434 preceded the structural proof-file supplement. Their median CPU was 5503103000 ns and their largest kernel high water was 31207424 bytes. In C1 the simultaneous session observation was 672968704 bytes but the largest single-process sample was 246779904 bytes. The stronger sufficient screen requires ten times candidate memory to fit the smaller number. The Q candidate failed this screen because $312074240>246779904$. All three Q results, timings and logs are retained, separately from the selected implementation.

The [replacement SO11 candidate](../packed_orthogonal_20261212/README.md), sealed at e99197883a655f92ceb5b8d3c3b7a81342cf2f3f, packs trace letters and determinant exponents, bounds the coefficient cache and releases completed intermediates. All three R runs used the complete supplementary checkout. All six chain certificates and all six orbit lists agreed byte for byte. Only R enters the SO11 candidate columns in both tests. There was no change to the references, gates, mathematical scope or timing code.

## Measurement and disclosure

Each run used a new workspace and isolated process session, with one logical CPU and BLAS and OpenMP thread counts of one. Concurrent measured sessions used disjoint CPUs. The unchanged reference implementations may spawn workers within that affinity. The registered accountant takes CPU from wait4 including waited descendants, in integer nanoseconds at microsecond resolution. Each reference peak is at least as large as any individual resident observation. Candidate executables have one process each, so their kernel high waters bound total process-tree RSS from above. This double inequality tolerates missed reference spikes. The monitor also stores simultaneous samples at the maximum, sample counts, maximum sampling gaps and disk usage. The operating system file cache is shared. No trial reads a previously generated mathematical answer or task-specific cache.

The first structural checkout lacked SFT_STRAIGHTENING.md. The verifier must hash it for the receipt. A1 stopped at that operation. A2 was already underway on its own pinned core and stopped at the same point. Both failed logs and counters are retained and neither contributes a time or an output. The scheduled A3 on the incomplete checkout was cancelled before execution. A1proof, A2proof and A3proof each performed the entire driver in a new directory after the supplemental registration. The C2, C3 and D2 jobs were moved to idle CPU slots ahead of their original queue positions. Their old schedule entries later encountered already existing output directories and exited at launcher preflight, before a second driver invocation or stopwatch. The cancelled launch of the old A3 entry likewise stopped at preflight. No completed measurement was discarded. All original competitors have three eligible results. Publication hashing and unpacking do not enter the measured times.

## Audit and reproduction

In a checkout containing the linked releases, run the following in this directory. Python assertions must be enabled.

~~~sh
python3 -B check.py
python3 -B check.py --extract /tmp/fresh-panel-audit
~~~

The reader checks archive hashes, both reference locks and their one-file difference, every complete driver postcondition through the registered summarizer, exit status, ordered replicate identities, CPU arithmetic, affinity intervals, captured logs, inventory digests, complete candidate bytes and all median and peak inequalities. It verifies the recorded failures separately. It does not execute the scientific solvers. For a fresh timing experiment, use the commands from the linked registrations and candidate directories.

The numbered base64 parts concatenate in lexicographic order to one XZ-compressed tar stream after decoding. The archive contains all 33 successful outer receipts, their exact execution logs, the source-driver result and verification files used by the accountant, detailed stage logs and a SHA-256 inventory of every work file. Large transient reference matrices and caches are represented by their recorded hashes and can be regenerated from the sealed sources. Machine path prefixes in command logs only identify the original working directories. No external file path is required to run the archive checker.
