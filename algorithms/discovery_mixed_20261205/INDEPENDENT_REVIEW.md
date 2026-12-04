# Independent acceptance review

The complete mixed-flavour quotient algorithm and its modular zero-only
shortcut satisfy the mathematical conditions stated in
[`PROOF_REVIEW.md`](PROOF_REVIEW.md). Accepted native packets must pass
[`independent_review.py`](independent_review.py); current packet coverage is
recorded in [`PANEL.json`](PANEL.json).

## First independently completed mixed packets

Both tasks have `Sp(3)`, source length `7`, source exterior degrees `3,5`,
and target degree `4`.

| Native weight | Exact stable image | Exact finite image | Complete identity image | Fortuity | Reconstructed native frame coordinates |
|---|---:|---:|---:|---:|---:|
| `(2,2,3,1,0)` | 59 | 59 | 0 | 0 | 48,427 |
| `(2,2,2,2,0)` | 61 | 61 | 0 | 0 | 31,844 |

The reviewer checks all `211+166=377` literal source derivatives, complete
highest-weight bases and dimensions, every native frame coordinate, exact
rational stable ranks and the finite-image minors. Both complete source
identity kernels are zero-dimensional. These two packets test the coupled
degree assembly and source completeness; they do not by themselves exercise
nonempty source-identity elimination.

## Generic zero-only algorithm checks

[`MODULAR_ZERO_REVIEW.json`](MODULAR_ZERO_REVIEW.json) records 180 independently
generated compatible rational chain-specialization problems. Exact Fraction
Gaussian elimination and explicit rational source kernels give the reference
quotients. The new helper proves 137 zeros and retains 43 unresolved cases.
All decisions agree with the exact reference. No unlucky inputs were skipped.

Two additional cases check the logical boundary: an actual zero quotient
whose modular upper bound is one remains unresolved, and an actual
one-dimensional quotient also remains unresolved. Nine malformed input
mutations are rejected, including floating source and differential matrices.

[`REVIEW_CONTROLS.json`](REVIEW_CONTROLS.json) additionally checks a coupled
kernel that is lost by separate source-degree calculations, 36 literal mixed
native evaluation coordinates, four dropped/wrong-degree mutations and three
empty-kernel boundary shapes.

## Retained limits and development records

These results decide classical fortuity in their registered complete native
blocks. They do not establish primitive-product independence, a new generator
family, quantum survival or a performance gate. Positive modular upper bounds
are never reported as positive or zero quotient decisions.

The historical matrix/exterior evaluation kernel is shared; the reviewer
rebuilds its full coordinate output and uses separate NumPy word controls.
Literal `Q0`, raising, character enumeration, rational rank construction and
mixed-coordinate assembly provide the stated independent checks. The modular
identity checker solves one global kernel system instead of the producer's
blockwise systems.

Initial producer sources are authenticated against their archived original
bytes. The first metadata-schema review failure and the generic JSON/FLINT
interface development failures are retained. Successful source pins and
constructor outputs have not been rewritten to conceal those attempts.
