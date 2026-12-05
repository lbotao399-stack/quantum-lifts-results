# Independent mathematical and implementation review

## Verdict

The bounded integer word evaluator passes the independent checks in
`INDEPENDENT_TRACE_REVIEW.json`. The proof of the signed arithmetic bound is
given separately in `INTEGER_BOUND_REVIEW.md`. This review establishes the
arithmetic replacement and its tested cache behavior. It does not award a
performance gate, claim a new fortuitous class, or decide a quantum lift.

The exact source hashes used by the completed run are recorded in the JSON
receipt. All four reviewed/checker source files were unchanged during that run.

## Decisive independent checks

`independent_exact.py` constructs matrix-valued exterior polynomials with
nested Python lists and arbitrary-precision integer arithmetic. It computes
Grassmann signs by counting inversions between the actual ordered generator
subsets. It imports neither the producer's arithmetic nor the historical
C++ evaluator.

The executed comparison covers 1,224 exact coordinates, including full
integer outputs, their reductions at two other primes, and outputs after a
signed input entry changes while the original random seed remains fixed.
The inputs cover degrees zero through five, one and two evaluation points,
variable trace lengths sharing prefixes, multitrace exterior products, and
repeated odd letters. Twelve malformed or unsafe inputs are rejected.

The output-alias check overwrites every entry of a returned output array and
then asks for the same words again. The cached exact outputs remain unchanged.
The prime-change check confirms that identical signed integer input tensors
reuse the same computed words. The input-mutation check confirms that changing
the actual tensor data forces recomputation and gives the independently
calculated result. Inconsistent signed and modular tensor views are rejected.

## Reviewed correctness details

The prefix matrix stack stops before each trace's last letter. Its reused
prefix length is bounded by both traces' lengths minus one, so a shorter
trace that is a prefix of a longer trace cannot introduce an uninitialized
matrix into the cache. The final contraction directly evaluates the same
trace of the prefix times the last letter.

The cache uses equality of the complete serialized input frame and encoded
word. Python hashing only locates dictionary candidates; equality of a hash
digest is not treated as equality of mathematical inputs. Its output arrays
are copied before caching and made read-only. Complete shared input frames
are reference-counted in the explicit cache accounting. That accounting is
not asserted to be a bound on total process RSS.

The signed/modular input consistency guard and exact byte-equality cache key
were strengthened during review, before this passing receipt. The retained
integer bound also rejects the `INT64_MIN` absolute-value hazard before an
unchecked arithmetic call. Existing native coefficients, subset ordering,
signs, and trace normalization remain unchanged.

## Reproduction

With the repository's numerical dependencies available, run from its root:

```sh
python3 algorithms/discovery_trace_20261205/independent_review.py \
  --output /tmp/independent-trace-review.json
```

Complete discovery and all certificate verification must be measured
separately before attributing any end-to-end speedup to this change.
