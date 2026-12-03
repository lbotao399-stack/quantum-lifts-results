# Complete SO(11) panel evidence

The release files here are outputs of the common group/charge/output entry,
starting from an empty work directory and authenticated code-only public
inputs. The task scope is the one published in commit
`56ea74f238757e8cd3126c2ea1393026aebd4ec1`.

The full command and mathematical definitions are in
[SO11_README.md](../../SO11_README.md) and
[SO11_METHOD.md](../../SO11_METHOD.md). The exact result is

```
Q(O0 + hbar O1 + hbar^2 O2 + hbar^3 O3) = 8640 hbar^3 S^6.
```

`RUN.json` records the complete common-entry execution. `RECEIPT.json`
records every construction and independent-verification stage.
`INDEPENDENT_CHECK.json` authenticates the complete `certificate.json`,
whose two generated finite-relation payloads are included as sibling
files. `CODE_SNAPSHOT.json` pins the nine production/verifier sources at
both ends of the run. `source-inputs.json` pins the 321 extracted code
files and records that no archived answer file was installed.
`MANIFEST.json` authenticates the other release files in this directory.

This is correctness evidence. It is not a formal paired performance
measurement, a proof of a tenfold speedup, or a new physical differential.
The source and every correction are generated without expanded source,
dual, relation-basis or selected correction coefficients as inputs.

Concurrent public commit
`2a7be65b0a6a6984c15b8f62ede9a0196fb81e9a` already credited `F-B03` through
a separate complete panel. This tensor-natural source and marked-cyclic
method therefore supplies supplemental independent evidence and claims
**zero additional score points**.

## Supplemental independent-backend comparison

The `supplemental` directory preserves an earlier complete mathematical
packet, both generated relation payloads, and two full independent checks
of that same packet:

- `INDEPENDENT_PYTHON_CHECK.json`: the original ordered trace-log
  recurrence evaluated entirely in Python.
- `INDEPENDENT_NATIVE_CHECK.json`: the same complete independent checker
  with only that original recurrence compiled, retaining all ordinary
  presentations and explicit tile counts.
- `FULL_BACKEND_COMPARISON.json`: exact equality of all 24 non-timing
  fields of the first receipt, including every decisive source and weight
  hash. The nine stage names also agree.
- `production-source-snapshot.tar.gz`: the four production files and two
  original verifier files used for that packet. This preserves their
  actual versions before the final verifier-selection edit.

All 2,537 source coefficients were regenerated in both checks, including
the 157 zero coefficients. The checks also reconstruct all 25,221 native
quantum parents, all 257 first-action and first-correction coordinates,
both complete adjoint unions, all 56 correction and 29 lower-relation
rows, and all 127 terminal columns with 233 primitive words. The new
final packet has its own separate exact check and source snapshot.

The `.gz` payloads use ordinary gzip. To reconstruct the supplemental
packet for a direct independent replay, decompress each of the three
`.json.gz` files into one directory; the two relation filenames must
remain siblings of `certificate.json`. Supply a fresh code-only input
tree from `public_inputs.prepare`, then invoke
`so11_independent_certificate.py` or
`so11_independent_certificate_native.py` with `--sources`,
`--certificate` and `--output`. This is a certificate replay; the complete
unseeded construction is the common-entry command linked above.

`REFERENCE_INTERRUPTED.json` and its compressed log record an optional
original-source development reference stopped by the parent during its
181,596-parent first action. It had completed its preceding four stages.
It is not a complete accepted baseline and earns no timeout, performance
or scientific credit.
