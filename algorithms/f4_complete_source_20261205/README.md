# Durable native F4 middle-basis construction

This is an explicitly bounded attempt to construct the complete 3720-dimensional
one-second-jet source. The trial is **not a completed basis or a scored gate**.
It does not assume that full26 traces span the F4 invariant space. The 10007
incoming cochains, 704 terminal cochains, full classical maps and every
homogeneous direction remain additional L-C04 obligations.

The initial evaluator and complete finite workload were registered at commit
`2f013c93bfc2599870dba8efbe30c0d549f3c035` before any new bank evaluation.
The original uncommitted 1945-column trial cannot be recovered from its summary;
this attempt generates and saves every actual recipe from its stated seed.

## Exact computation and retained data

Each of 8192 recipes is a literal product of full26 traces with one odd second
jet and twelve even first jets. The complete fourteen-slot epsilon contraction
has heights `(4,4,3,3)`. Cases are distributed according to the previously
computed universal trace-partition bounds, including every marked partition.
These bounds allocate work; they are not an invariant-spanning assertion.

For every recipe, the program evaluates all six second-jet slots and all 52
native colours at all 24 fixed first-jet assignments. It saves all 7488 modular
coefficients and the 24 exact classical-action values. The copied source,
native generators, compiler version/command, binary, complete recipe bank,
frame blocks, selected native cochains and frame-coordinate indices are pinned.

The word cache performs only integer matrix arithmetic. Each entry is a signed
sum of at most four dot products of length 26, so the largest absolute temporary
bound is `4*26*1012^2=106510976 < 2^31`. The later binary64 BLAS contractions also
hold integers exactly: the largest rank update sums at most 3720 products of
residues no greater than 1008, giving `3720*1008^2 < 2^53`. No floating tolerance,
numerical rank, singular value or rounding-based zero test enters.

The frozen C++ comment prints `106512704` for that product. Its literal
multiplication is `106510976`; the executable contains neither decimal constant
and uses only the actual exact operations. The stated signed-int32 safety
inequality remains valid. This arithmetic comment erratum is retained explicitly.

Rows are reduced over the finite field of order 1009. The selected rows always
refer to original native recipes. A nonzero selected square minor therefore
proves rational polynomial independence, since every frame entry evaluates an
integer polynomial at an integer assignment. No rational dual or full polynomial
identity is inferred from a sampled zero. A rank below 3720 is only a lower bound.

Every completed recipe is flushed and recorded before the next starts. Complete
64-row blocks additionally save the entire reduced row basis and ordered pivots.
Resuming authenticates scientific code, upstream sign/contraction sources, native
input, build receipt, recipe bank and reduced-basis checksum. A previously complete
attempt is immutable. The process uses one worker and one BLAS thread, at most
3 GiB address space and 3600 cumulative CPU seconds including imports, build and
all restarted processes. Wall-time receipts state their narrower measurement
origin explicitly; no performance gate is claimed.

## Run

From the repository root:

```sh
python3 -B algorithms/f4_complete_source_20261205/build.py \
  --library /tmp/f4-native-words.so --receipt /tmp/f4-native-build.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B algorithms/f4_complete_source_20261205/run.py \
  --library /tmp/f4-native-words.so --build-receipt /tmp/f4-native-build.json \
  --output /tmp/f4-native-bank --max-blocks 1

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B algorithms/f4_complete_source_20261205/run.py \
  --library /tmp/f4-native-words.so --build-receipt /tmp/f4-native-build.json \
  --output /tmp/f4-native-bank
```

The first invocation deliberately pauses after a full 64-recipe block; the second
authenticates and resumes it. Compile to a fresh receipt path for an independent
run. Successful published results must additionally supply an independent
reconstruction of their selected minor. The current `rank-controls.json` checks
the rank transport against python-flint on separate complete small matrices,
including dependent columns and a saturated row space; it is not an F4 result.
