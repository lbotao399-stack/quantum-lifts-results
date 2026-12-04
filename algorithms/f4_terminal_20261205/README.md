# Forty-eight fresh full-cubic native terminal directions

The registered first 48 candidates from the existing literal four-cubic bank
are all independent of the preceding 543 native terminal cochains and of one
another. The exact sampled rank is **591**, with determinant **6 modulo 1009**.
The invariant-polynomial and rational-reduction argument in `PROOF.md` converts
this nonzero minor into a characteristic-zero native independence lower bound.

This packet was frozen before the complete separate integer tensor replay.
Its algebraic checker is complete, and its local native differentiation
controls pass; a full independent native replay must be reported separately.
Do not read the algebraic inverse checks as a claim that another evaluator has
already recomputed every native coefficient.

## Exact result and retained scope

| Quantity | Exact count |
|---|---:|
| Independently certified starting cochains reused | 543 |
| Fresh attempted original bank candidates | 48 |
| Fresh independent cochains | 48 |
| Combined exact sampled rank | 591 |
| New complete native derivative coordinates | 48 × 5 × 208 = 49920 |
| New complete native middle-preimage coordinates | 48 × 5 × 312 = 74880 |
| Two full inverse products | 2 × 591² = 698562 entries |
| All retained sampled rows reconstructed | 591 × 1040 = 614640 entries |
| Independently reconstructed native commutator entries | 723320 |
| Complete native gauge checks | 12480 |
| Flavour checks | 3120 |
| Complete source-to-terminal scalar checks | 240 |
| Directions still missing from terminal target | 704 − 591 = 113 |

All original candidate IDs 0 through 47 were evaluated at all five original
points and retained. No zero or dependent attempt is removed. The rows retain
all 52 colours in each of four first-jet derivatives and six odd second-jet
coefficients. The latter are the exact classical preimages obtained by
replacing the left commutator with the original second jet.

The raw cubic and original inverse metric have coefficient one at every
vertex/edge. The cubic metadata 28/3 is not divided out. The evaluator imports
no colour-projector construction, selected colour channel, or historical
selected Albert rows. It differentiates every one of the fourteen first-jet
occurrences. The complete native matrices and full cubic inputs are pinned.

The complete 704-dimensional terminal basis, full 3720-source action and
L-C04 remain open. No new score, Pro-budget discovery, speedup, or complete
finite-bank span is claimed.

## Independent controls and resources

Development controls evaluated original candidates 0 and 17 at the first
point. All 208 terminal derivatives and 312 source coefficients passed Euler,
flavour and source-action checks. Eight half-tensor entries agreed with a
separate full literal-word expansion. The derivative at native coordinate 0
of candidate 17 was independently computed by ordinary forward dual numbers
and equalled 735. These development candidates were disclosed in the later
production registration; there is no held-out prediction claim.

The producer uses binary64 arrays only for exactly representable integers,
with all reduction-free products bounded by 468009228544, strictly below
2^53. Rank computation uses finite-field arithmetic. The separate checker
imports neither the producer nor an elimination library: it reconstructs the
full saved matrix from the retained basis and checks both exact inverse
products using bounded int64 arithmetic. It independently reconstructs the
native commutators, all gauge tangents and the Q0 insertion coefficients.

| Stage | CPU seconds | Peak process RSS bytes |
|---|---:|---:|
| Development pilot | 10.298901446 | 440131584 |
| Registered 48-candidate production | 325.711110913 | 518991872 |
| Separate algebraic checker | 4.598185912 | 102187008 |

The production soft limit was 330 CPU seconds and hard limit 370 CPU seconds,
with one worker, one BLAS thread and a 2147483648-byte address-space bound.
All 48 candidates completed within the soft bound. Separate stages are not a
simultaneous aggregate-memory claim. Existing baseline computations were
reused transparently, so this is not an end-to-end performance trial.

## Reproduction and complete data

The archive preserves 203 logical files, including every raw vector, all six
intermediate rank certificates, the authentic 40-row running checkpoint,
original receipts and execution logs. Identical duplicate files are stored
as authenticated tar hard links only. Its SHA256 is
`7253dfa00a421afa4d9c883ff3977a241b42cd852dc22cba42690a9e4ff122dd`.
The complete 6383981-byte archive is split into ten parts no larger than
700000 bytes; `publication/reassembly.json` records successful authentication.

From the repository root, reassemble the two existing public archives:

```sh
python3 -B algorithms/f4_native_checkpoint_20261204/basis_saturation/publication/unpack.py \
  algorithms/f4_native_checkpoint_20261204/basis_saturation/publication/primary \
  --destination algorithms/f4_terminal_20261205/runtime/primary
python3 -B algorithms/f4_native_checkpoint_20261204/basis_saturation/publication/unpack.py \
  algorithms/f4_terminal_20261205/publication/data --destination .
python3 -B algorithms/f4_terminal_20261205/verify.py
```

The first command authenticates all 513 unchanged baseline files. The second
refuses to overwrite different existing bytes. The checker uses Python and
NumPy only. The producer additionally needs the recorded python-flint build;
`ENVIRONMENT.json` records the actual software. `run.py` is the exact
registered producer, and `native_albert.py` is its full native evaluator.
Reproducing an execution should use a separate checkout/output copy to retain
these frozen receipts unchanged.

Production checkpoint digest:
`86387e164f6a89651909cd6ab22e59b6791f94eeb6eb52a57d6c82ecfe18ccf2`.

Production receipt file SHA256:
`a154848f18e7ea0811eaa47fbd7461d353f244b994e41dda5eb34c05a5b008f1`.
