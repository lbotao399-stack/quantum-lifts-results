# Complete native output (1,0,0,6): construction in progress

The complete equation retains **1117 original variables** from ten input
types. There is **no coupled rank claim and no score credit** in this packet.
The original 30112-variable scalar/ghost problem, both old homogeneous dual
directions, and both compatibility rows remain required.

## Complete construction

Use every one of the existing **202 scalar copies** of shape (2,2,2), tensor
with the complete exterior cube, solve every highest presentation, and
impose the remaining adjacent one-box transfer on all native output rows.
The first adjacent transfer is already imposed in each complete two-column
input. The second is imposed on the full sum over input types and copies.
The reconstructed tensors are checked again against their full highest
equations and their remaining transfer.

| Input label | Raw exterior-cube seeds | Complete coupled highest domain | Final scalar copies | Ghost copies | Original variables |
|---|---:|---:|---:|---:|---:|
| (0,0,0,6) | 2108 | 296 | 37 | 2 | 74 |
| (0,0,0,8) | 67 | 11 | 2 | 1 | 2 |
| (0,0,1,5) | 1697 | 496 | 44 | 1 | 44 |
| (0,0,2,4) | 903 | 391 | 39 | 3 | 117 |
| (0,1,0,4) | 4265 | 1276 | 118 | 1 | 118 |
| (1,0,1,4) | 2389 | 1063 | 100 | 3 | 300 |
| (1,0,1,5) | 365 | 181 | 16 | 1 | 16 |
| (1,1,0,4) | 1037 | 482 | 51 | 2 | 102 |
| (2,0,0,4) | 3650 | 979 | 113 | 3 | 339 |
| (2,0,0,6) | 95 | 33 | 5 | 1 | 5 |
| **Total** | **16576** | **5208** | **525** | **18** | **1117** |

The raw seed count in the direct three-column construction is 710347. The
smaller construction is an exact use of complete (2,2,2) tensors; it keeps
every copy and every native equation. The largest individual initial
highest-presentation system has 236 columns. The largest remaining transfer
system has 1276 columns. Modular pivots select rational equations only;
the rational kernel and all native reconstructed equations must pass.

All native ghost coefficients for this output are nonzero, and its complete
four-ghost highest coordinate consists of one exterior word. Therefore the
1117-variable equation factors through 525 scalar combinations. It retains
at least 592 kernel directions before any cross-type scalar cancellations
are considered. These directions must remain in the full solve.

## Exact recursive control

The new recursive construction reproduces the independently checked
two-copy (0,0,0,8) pilot under the invertible change of scalar basis

\[
\begin{pmatrix}51051/4&0\\0&20020\end{pmatrix}.
\]

The check compares **all 964 scalar coordinate rows** and **all 60235
marked coordinate rows**. It is implemented in
`ten_type_control_review.py`; its receipt is
`ten-type-control-review.json`. This establishes the recursive control,
not the remaining nine scalar types or their coupled equation rank.

Reproduce the control from the repository root:

```sh
python -B algorithms/f4_matter_extension_20261213/ten_type_run.py --work /tmp/f4-ten-control --types 0008 --seconds 120
python -B algorithms/f4_matter_extension_20261213/ten_type_control_review.py --work /tmp/f4-ten-control/0008 --output /tmp/f4-ten-control-review.json
```

## Running campaign and resource receipt

Local registration was written at **2026-12-13T16:55:52Z**. The driver
manifest was created at **2026-12-13T17:01:29.433443439Z** and written at
**17:01:29.435885987Z**. The driver did not separately record an absolute
launch timestamp. Public publication follows the local registration and
the run start.

`ten-type-start-snapshot.json` preserves the initial manifest, source pins,
the completed control campaign, and completed stage receipts at its stated
snapshot time. The active work directory is
`/workspace/scratch/7bb92351d208/f4-ten-type-full`. Do not duplicate that
active run. Its actual elapsed cap is **2700 seconds**; the registered
maximum is 3600 seconds. Other limits are one simultaneous mathematical
CPU core, 12 GiB per-process address space, 10 GiB of task data, and 2 GiB
per file.

Reproduce the whole campaign in a new directory when the active run is
finished:

```sh
python -B algorithms/f4_matter_extension_20261213/ten_type_run.py --work /tmp/f4-ten-complete --seconds 3600
```

The current drivers construct scalar and marked factors only. A complete
coupled rank/kernel certificate additionally requires every literal ghost
contraction constant, independent full native checks, and the complete
sum over all ten types. It must retain every cross-type cancellation.
