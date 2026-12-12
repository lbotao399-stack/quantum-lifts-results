# Cold reference release for the unchanged three-task performance panel

This registration covers F-B04 and F-B05. It earns no points by itself. The [manifest](PANEL.json) specifies the domains, permitted inputs, complete mathematical outputs, competing implementations, exclusions, controls and hardware. The [source lock](sources.json) includes all code hashes, with every original fetched from the indicated immutable commits. There are seven complete reference cases per repetition. All run with full scientific verification.

| Task | Complete original drivers |
|---|---|
| Sp3 | reusable plus autonomous Sp3, optimized native with independent replay |
| SU3 | reusable plus all parity channels, optimized native plus independent Cartan and frame checks |
| SO11 | reusable with full direct first image, optimized native with independent Pfaffian replay, structural reduction with independent verification and mutation controls |

The driver names in the table are `reusable`, `native` and `structural`. Driver inputs and dependencies live in a clean source directory outside the repository. The preparation step reads only immutable public code and allowed manifests. It authenticates the mixed source archive as a whole and extracts only code. The two listed adapter changes replace Git-based dependency resolution for offline use, with every resulting file authenticated again. The charge-specific products, finite identities, adjoints, relation spaces, reductions and checks remain inside the timed driver. No stage reads an older certificate.

## Reproduction

Run in this directory with the dependencies in PANEL.json, public Git history available and Python assertions enabled. Use an empty destination that does not yet exist. A source-only mirror can be passed as the optional second bootstrap argument. Both methods verify identical hashes.

~~~sh
python3 -B bootstrap.py /tmp/source-release
python3 -B measure.py /tmp/source-release native SU3 1 0 /tmp/native-su3-1
~~~

Repeat for all task and driver pairs, repetitions one through three and a fresh output each time. The core argument is a single available logical CPU. Each run uses an isolated process session and empty task directory. Concurrent runs occupy disjoint pinned CPUs. All BLAS and OpenMP thread limits are one. The source tree is checked before and after execution. The cold condition concerns task-specific caches. Shared operating-system disk caches are not flushed.

Each driver constructs and scientifically verifies its own output. The external monitor obtains the exit status, process-tree CPU, simultaneous resident-set observations, kernel high-water observation, disk use, reported stages, independent-check status, output digest and the public scalar postconditions. Only log collection, postcondition comparison and file authentication for publication are outside the worker stopwatch. These checks do not replace any scientific verification. Reported stage clocks are the originals and can overlap. Only the full measured execution enters CPU comparisons.

To guard against a missed transient peak, compare the candidate kernel peak for an audited one-process implementation to a **lower** bound on the reference peak. One contemporaneous individual resident observation is always such a bound. The full session samples are also published with the peak breakdown. Summing historical per-process high waters could falsely overstate the speed-independent memory reduction and is forbidden. Use the minimum reference memory bound even across implementations. No unobserved, incomplete or timed-out execution contributes to a speed ratio.
