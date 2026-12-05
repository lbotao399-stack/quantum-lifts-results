# Independent integer native tensor differentiation

This package reconstructs the full literal Albert graphs independently of
the producer's binary64 BLAS and automatic differentiation tape. It uses the
unchanged native26 matrices, cubic, inverse metric, epsilon signs, and all
fourteen first-jet occurrences. Every evaluated point exports all208 terminal
derivatives and all312 coefficients of the left one-second-jet preimage.
No colour decomposition or normalization change is introduced.

The separate right-opening extension also retains all312 right preimage
coefficients and their312-coordinate difference. The difference is the
classical boundary of the graph with both commutators replaced by ordered
odd second jets. This supplies actual middle cochains, without claiming a
complete3720-dimensional middle basis or a new fortuitous class.

## Independent arithmetic and differentiation

`check.py:rational_corners` constructs the full metric inverse and both
four-index corners with Python `Fraction` and sparse literal cubic sums.
No dense producer tensor operation is imported. Exact rational denominators
are retained until reduction at1009 or1013. Each native generator and every
source input is authenticated in the execution registrations.

`forward_dual.cpp` propagates a scalar and an ordinary directional derivative
through each entire tensor contraction. Both ordinary first-jet occurrences
and all four terms in a commutator variation are included. This implementation
does not use reverse differentiation.

`integer_reverse.cpp` independently writes the epsilon-four and epsilon-three
adjoint contractions explicitly. It has no automatic tape and imports no
producer code. Matrix derivatives sum all three remaining tensor indices;
the left commutator is formed before transposition. The join permutation
is inverted when transporting the right covector, as required by the actual
closed graph. The left-only commutator covectors are contracted against all52
native generators to obtain the312 source coefficients. Both halves enter
the208 terminal derivatives.

At the largest registered prime1013, each axis application accumulates at
most26 products and a forward tangent at most52 products:

```text
26 * 1012^2 = 26627744 < 2^32
52 * 1012^2 = 53255488 < 2^32
26^3 * 1012^2 = 18000354944 < 2^64
2 * 26^4 * 1012^2 = 936018457088 < 2^64
```

The last two bounds cover an opened matrix coefficient and a complete
forward-dual scalar contraction. Signed commutators use int64. Every
tensor addition and complete contraction is reduced before reuse. There
is no floating tolerance, floating rank, or probabilistic identity test.

## Frozen development controls

The four first controls use original recipeIDs0and17, a fresh native point
seed2026120509, and primes1009/1013. They compare all913952 lower/upper corner
entries, scalar values, and a fully specified native208-coordinate
directional derivative. Every comparison passes. `check-*-*.json` preserves
the actual direction coefficients and resource receipts.

`REVERSE_CONTROLS.json` then compares every208+312 coordinate from the
separate integer implementation with the producer and the already computed
forward-dual controls. `RIGHT_CONTROLS.json` separately checks the additional
right source and middle boundary; it does not alter the original first48
kernel or replay registration. These are disclosed development controls,
not by themselves the independent reconstruction of a complete rank minor.

The [peer review](PEER_REVIEW.md) checks all native conventions, array-index
maps, arithmetic bounds, and the separation from the producer implementation.
Its initial review deliberately leaves the subsequent complete-row replay
pending.

## Complete-row replay and resource accounting

`replay.py` authenticates every requested saved row and its raw decompression
hash before computation. It reconstructs every208+312 coordinate and scalar
at all five fixed points, and writes an atomic receipt after each point.
The final receipt determines the actual completion status; a partial file
must never be called a completed replay. All543 original trace rows are
explicitly reused from their already published independent certificate.

The first complete replay has a1200CPU-second aggregate allowance, including
its separate native build and full-gradient controls. The process itself
has a1040-second early guard and1100/1120-second soft/hard limits. The earlier
forward-dual development has its separate180-second registration. Resource
charges from different stages are recorded separately and must be added
when evaluating their common registered allowance; a process limit alone
does not implement that accounting.

The later right-opening controls and follow-up replay have a distinct
prospective budget in `RIGHT_REPLAY_PLAN.json`. They do not retroactively
enlarge the first replay's allowance. Peak RSS entries refer to individual
processes, not an unmeasured simultaneous process-tree maximum. No Pro-budget
discovery or performance ratio is claimed.

## Reproduction

Use a disposable checkout to preserve the published receipts. Python, NumPy,
and a C++17 compiler are required; the independent native reconstruction uses
neither FLINT nor the producer's evaluator. The producer is imported only
by the explicitly labelled development comparison scripts.

```sh
python3 -B algorithms/f4_tensor_independent_20261205/build.py
g++ -O3 -std=c++17 -shared -fPIC \
  algorithms/f4_tensor_independent_20261205/integer_reverse.cpp \
  -o algorithms/f4_tensor_independent_20261205/runtime/integer_reverse.so
```

Materialize the first48 data with its published archive unpacker. Then run
`replay.py` with that immutable `results/receipt.json`, the frozen producer
`plan.json`, a new output filename, and `--stop 48`. The replay creates a new
registration that pins the freshly built binary. Archive bytes and scientific
values are compared exactly; new resource counters need not equal historical
timings.

The native rank conclusion additionally requires the original combined
selected minor and its two exact inverse-product checks. Neither a successful
scalar directional control nor a partial replay substitutes for that full
certificate. The704 terminal target, full3720 source and complete adjacent
action remain distinct obligations of the unchanged L-C04 gate.
