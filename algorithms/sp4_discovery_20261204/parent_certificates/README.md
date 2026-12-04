# Registered direct parent transport

The input is the actual 6171-term omega representative from the complete
classical quotient. The four registered suspended odd actions are applied
in the original order, followed by the four registered reverse actions
in reverse order. Every intermediate native polynomial is saved in full.

| Step | Action, zero-based flavour/dotted indices | Native trace terms |
|---:|---|---:|
| 0 | Actual omega input | 6171 |
| 1 | Forward `(1,0)` | 16788 |
| 2 | Forward `(1,1)` | 26501 |
| 3 | Forward `(2,0)` | 50494 |
| 4 | Forward `(2,1)`; parent | 47330 |
| 5 | Reverse `(2,1)` | 50494 |
| 6 | Reverse `(2,0)` | 26501 |
| 7 | Reverse `(1,1)` | 16788 |
| 8 | Reverse `(1,0)`; returned omega | 6171 |

The saved parent has native dotted-first weight `(1,1,7,2,2)` and length
11. The complete returned polynomial is **exactly 72 times the original
omega**, checked coefficient by coefficient. The complete native-word
detector also evaluates the returned class to 72 and the original class
to one. The original defining trace and divided-Taylor normalization are
unchanged.

The already certified uniform odd anticommutators and preservation of the
complete finite trace ideal imply parent closure. A finite parent boundary
would return a finite boundary, contradicting the nonzero complete omega
detector. A stable closed lift would return a stable closed class, whereas
the complete universal closed-class image in the omega quotient is zero.
Thus the return establishes parent non-exactness and classical fortuity,
conditional on the complete omega certificate.

`casimir_representation.json` is the separately established representation
certificate with actual omega class Casimir eigenvalue −37. The statement
that the parent cohomology class is highest weight uses that representation
argument; this direct packet does not assert literal highest weight of the
unprojected cochain. Proper products, all descendant sources and prior-family
equivalence require their separate primitive audit.

## Native polynomial format

Every `*.jsonl.gz` file is a lossless gzip stream. Each decompressed line is
`[rational_coefficient_string, native_encoded_trace_word]`. Trace words use
the same nested Taylor-letter representation as the complete classical
packet. All words are ordered canonically; no term is omitted.

`step_04_parent.jsonl.gz` contains the full 47330-term parent.
`step_08_returned_omega.jsonl.gz` contains the exact return. The additional
`transposed_detector.jsonl.gz` is an exact sparse way to evaluate the complete
55-word outgoing detector. Its full possible source support is enumerated
by merging cyclically adjacent letters, since the literal classical action
splits one letter inside one trace. Each resulting coefficient is computed
using the independent literal differential. The stronger literal scalar
return is checked independently of this transposed evaluation.

`PACKET_MANIFEST.json` authenticates every saved polynomial, receipt and
supporting input. Independent replay is recorded separately. The abandoned
central-projection attempt is retained in
`abandoned_projected_attempt.tar.gz`, with its source at interruption,
last log and observed exit code 130. It produced no parent certificate and
is unused by this result. Resource records make no performance or Pro-budget
claim.

## Reproduce

From the repository root, choose an empty output directory:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B algorithms/sp4_discovery_20261204/parent_transport_direct.py --workdir algorithms/sp4_discovery_20261204/certificates/sp4_classical_20261204 --casimir-certificate algorithms/sp4_discovery_20261204/parent_certificates/casimir_representation.json --outdir EMPTY_PARENT_OUTPUT_DIRECTORY
```
