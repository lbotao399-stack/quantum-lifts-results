# Independent exact review

The complete inventory passes the independent calculations below. The first
image, its finite-colour quotient, and the fifth induced differential remain
undecided. The score change is **0**.

## Independently recomputed integers

[verify_inventory.py](verify_inventory.py) uses Python's standard library;
it imports neither of the production character modules.

1. An integer coefficient recurrence gives **257** in the control weight
   `(4,4;2,2,2)` and **59169** in `(6,6;4,4,4)`, using **53** and **249**
   trace generators. Even generators update coefficients in increasing total
   degree; odd generators update in decreasing total degree. Thus every
   allowed even multiplicity and both allowed odd multiplicities are counted.
   This differs from the production array multiplication. The stated stable
   trace-generator presentation remains a shared mathematical input.
2. Literal connected border strips with no two-by-two square implement the
   Murnaghan--Nakayama rule; the identity class uses the hook-length formula.
   These characters verify the complete induced-character identity for
   `(2,2,2,2,2,2)` and `(4,4,4)` on **all 1575 conjugacy classes** of the
   symmetric group on 24 letters. The ten distinct listed partitions, each
   with multiplicity one, therefore exhaust the decomposition. This check
   does not repeat the production tableau enumeration or its bead algorithm.
3. The independent characters contract the archived finite-rank relation
   characters on **all 1575 classes at length 24** and **all 1255 classes at
   length 23**. At jet excess one, each fixed point contributes one half of
   the character with that fixed point replaced by two fixed points, plus
   one half of the character with it replaced by a two-cycle. This explicitly
   evaluates the symmetric second jet without calling the production jet
   routine. All ten results are integral and agree exactly:

| Taylor partition | Length 23 | Length 24 |
|---|---:|---:|
| `(9,6,3,3,3)` | 0 | 0 |
| `(9,7,3,3,2)` | 0 | 0 |
| `(8,6,3,3,3,1)` | 13 | 6 |
| `(9,8,3,3,1)` | 0 | 0 |
| `(8,7,3,3,2,1)` | 0 | 0 |
| `(7,6,3,3,3,2)` | 82 | 25 |
| `(9,9,3,3)` | 0 | 0 |
| `(8,8,3,3,1,1)` | 0 | 0 |
| `(7,7,3,3,2,2)` | 10 | 8 |
| `(6,6,3,3,3,3)` | 90 | 42 |
| **Complete sum** | **195** | **81** |

The full 81-dimensional terminal relation space includes **39** relations
outside the last Taylor type; the full predecessor has **105** outside it.
The 59169-dimensional balanced weight is the stable ordered space before
finite relations and spin/flavour-singlet selection. These are different
spaces and different counts.

## Independence and provenance

The finite-rank adjoint character tables are **shared production inputs**.
Their complete cycle coverage and exact hashes are checked, but their
orthogonal invariant-theory derivation is not independently reconstructed.
No native finite-colour relation recipe or classical/quantum map is built
by this review. The selected fifth-ancestor dimensions **4322** and **1241**
remain attributed production results.

The verifier checks both vendored native files byte-for-byte against their
public baseline git blobs; checks the registration against commit
`9e34a8844efccbfb967e6f2f689fef9368caf2ad`; and checks every hash and byte count
in [RUN_MANIFEST.json](RUN_MANIFEST.json). Recorded production exit statuses
are authenticated as receipt data, not claimed as this reviewer's own runs.

The inherited selected-coordinate formula evaluates exactly to

\[
3\cdot\frac{1575}{2}\cdot(-8)=-18900.
\]

This checks substitution only. A nonzero stable coordinate does not decide
whether the complete image belongs to the finite relation span.

## Source-support proof review

[SOURCE_ORDER_SUPPORT.md](SOURCE_ORDER_SUPPORT.md) correctly distinguishes:

- Nonnegative dotted degree gives the unconditional formal cutoffs
  `r<=10`, `r<=13`, `r<=14` for the three registered targets.
- The smaller cutoffs `r<=7`, `r<=10`, `r<=11` require the inherited full
  Taylor Ward rule. Under that rule, `(p-r,p-r,3,...,3)` is a partition only
  when `p-r>=3`. The packet does not prove the all-order Ward assumption.
- Every homogeneous correction has Taylor degree minus letter count equal
  to one. The actual pinned fan formula contains exactly `k+1` functional
  derivatives and two output fields. Its inputs therefore contain at most
  `k+2` scalar slots, while its flavour shift consumes `3k`. For every
  integer `k>=2`, `3k-(k+2)=2k-2>=2`; the bare operation vanishes on these
  complete charge spaces, including inputs from different trace factors.

The last argument is already present in the public uniform third-order
proof and is correctly attributed. It reduces the formal continuation to
`Q0` and `Q1`; repeated corrections can still produce higher induced
obstructions. The proof supplies neither their ranks nor all-order survival.
The pinned manuscript, source inventory and earlier proof hashes actually
read for this review are retained in the receipt.

## Replay

From a clone retaining the baseline and registration git objects:

```sh
python -B algorithms/so19_first_image_20261208/verify_inventory.py \
  --out /tmp/so19-independent-review.json
```

[independent-review.json](independent-review.json) records the successful
independent run, exact integers, source hashes, shared inputs and limitations.
No projection or component truncation is used.
