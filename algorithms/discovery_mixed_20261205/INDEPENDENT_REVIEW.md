# Independent acceptance review

The complete mixed-flavour quotient algorithm and its modular zero-only
shortcut satisfy the mathematical conditions stated in
[`PROOF_REVIEW.md`](PROOF_REVIEW.md). Accepted native packets must pass
[`independent_review.py`](independent_review.py); current packet coverage is
recorded in [`PANEL.json`](PANEL.json).

All 39 prospectively registered decisions pass their independent checks:
33 character exclusions and six complete differential packets. There are
38 zero quotients and one recovered known positive class. The six complete
replays reconstruct 51,854,220 native frame coordinates, check 12,624 complete
literal source derivatives and verify 1,532,970 bounded-CRT zero coordinates.
The four complete registered mixed-flavour columns all have zero fortuity;
the two other tasks are the separately registered known-positive and large
identity-kernel controls.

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

## Positive rational fallback regression

The known `Sp(3)` weight `(3,3,5,0,0)`, length `9` packet passes the complete
independent rational replay with `1198-1081-116=1`. The review reconstructs
9,581,285 finite frame coordinates, checks all 2,870 literal source
derivatives and 1,463,970 bounded-CRT zero coordinates, and verifies the
exact detector pairing `[[1]]`. This is a known positive regression, not
a newly discovered primitive class.

The successful serial replay took 76,858,891,568 ns wall time and recorded
898,168 KiB peak parent RSS. It was a direct completed checker invocation,
without an enclosing process timeout. These are observed review resources,
not a discovery performance comparison or Pro-budget claim.

## Nonempty identity-kernel stress packet

The independently completed `Sp(3)` weight `(3,3,4,1,0)`, length `10`
packet has complete stable source dimensions `5605+645=6250` in exterior
degrees `5,7`, finite source dimensions `4956+564=5520`, and therefore
`6250-5520=730` independent source identities. The outgoing degree-6
space has stable dimension `1171` and finite dimension `941`.

The independent global modular source-kernel solve verifies all 730 identity
directions and 854,830 projected identity-image coordinates. The source
identity image has rank `230`, exactly the complete outgoing identity
dimension `1171-941=230`. Thus the complete result is

```text
fortuitous dimension = 1171 - 941 - 230 = 0.
```

This review reconstructs 35,601,911 native frame coordinates and checks
6,250 complete literal source derivatives. It proves that the source
identity image exhausts the entire outgoing identity space without
rationally reconstructing the 730 identities.

The checker records 285,553,436,235 ns wall time. The enclosing process-group
wrapper records 289,274,317,396 ns wall time, 289.037429 CPU seconds and
2,293,048 KiB child peak RSS. It completed with exit `0`, unchanged source
pins and no timeout under the 1,200-second limit and five-second termination
grace. The extra wrapper cost is retained rather than omitted from its
receipt. These remain validation costs, with no speed-ratio claim.

## Supplementary mixed rational reconstruction

The complete supplementary column has weight `(3,2,3,1,0)` and every length
`0` through `9`. Its length-7 map gives `865-865-0=0`; this map actually has
both target degrees `4,6`, with source degree `5` contributing to both.
The length-8 task disables the modular zero shortcut and reconstructs every
one of its 20 finite source identities over the rationals. Its exact result
is `272-257-15=0`, checked with 69,000 bounded-CRT zero coordinates. The full
rational mixed-degree branch is therefore exercised even though the final
fortuitous quotient is zero.

These two complete independent replays have 5,175,349 and 1,415,404 native
frame coordinates, and 1,957 and 1,170 literal source derivatives. Their
enclosing 600-second process-group guards completed without timeout in
19,245,478,077 and 9,732,312,795 ns, with unchanged source pins and exit `0`.
The literal overlap and resulting ordinary cohomology are audited separately;
they are not inferred from the quotient dimension alone.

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

The first heavy known-positive review attempt briefly overlapped the stress
constructor, contrary to this run's declared serial-heavy-process policy.
It was explicitly interrupted with exit status `130`, before producing an
accepted review. The separate interrupted log and receipt retain that
deviation. The subsequent complete successful replay began only after the
stress constructor had finished. No formal performance or budget gate is
claimed from these runs.
