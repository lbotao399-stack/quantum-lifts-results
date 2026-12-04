# Full-jet character screen for unseeded Sp discovery

**Result:** before constructing any trace word or differential matrix, an
exact character screen excludes **234 of 344** prospectively registered
blocks from classical fortuity. **126 excluded blocks have a nonempty
native source**; the other 108 have an empty source. The remaining 110
blocks are retained with rigorous upper bounds and require the native
differentials. No positive new class or score increase is asserted.

[Proof](PROOF.md) · [Fixed registration](REGISTER.json) ·
[All exact dimensions and bounds](screen.json) ·
[Independent complete replay](independent_check.json) ·
[Commands and resource receipt](RUN.json).

## The algorithm

The screen takes `Sp` rank and a complete native highest weight in the
existing dotted-first order. It generates all letter-content patterns,
contracts their complete signed cycle indices with the exact finite-rank
gauge character, and applies every dotted/flavour Weyl difference. It
uses all native divided-Taylor letters and every allowed derivative
distribution. Colour matrices, trace bases, selected evaluation frames,
saved ranks and candidate cochains are not inputs.

For each length, subtract the finite character dimension from the stable
one to obtain the complete finite-rank identity dimension. The connecting
map for the short exact sequence of identity, stable and finite complexes
gives the exact injection

```text
H^Y(C_Sp(N)) / image[H^Y(C_stable)] -> H^(Y+1)(I_N).
```

Consequently the fortuitous dimension belongs to

```text
[0, min(dim(C_Sp(N) at Y), dim(I_N at Y+1))].
```

An upper endpoint zero is an exact no-fortuity certificate. A positive
endpoint is an unresolved interval, not evidence for a class. Ordinary
cohomology is not claimed to vanish. The proof does not use an alternating
index as a substitute for the differentials.

The current complete solver accepts a frozen list of three exact tasks.
This new screen is generic for `Sp(N)`, `N>=3`, and any nonnegative dominant
native five-weight tuple. It can supply a lossless first stage to a future
generic discovery driver: only the exactly excluded sectors are skipped.
It does not by itself replace the remaining quotient and primitive tests.

## Complete registered window

The registration was published at commit
`870f8732575e78fe784ef5305b9d5f09be59b1c0` before the scan. It includes:

- ranks 3 and 4;
- dotted highest weight `(3,3)`;
- every dominant flavour triple of total 5 and every dominant triple of
  total 7;
- every length from zero through the sum of the five weight entries,
  together with the outgoing endpoint.

There are 5 flavour triples of total 5 and 8 of total 7. Thus there are
`2*(5+8)=26` complete weight columns and
`2*(5*12+8*14)=344` discovery blocks. Mixed flavours are included. This
specified window is not described as a complete physical level census.

| Complete outcome | Number of blocks |
|---|---:|
| Empty native source; no fortuity | 108 |
| Nonempty source; outgoing specialization injective; no fortuity | 126 |
| Nonzero identity upper bound; retained for differential calculation | 110 |
| **Total** | **344** |

The known positive examples are retained. Their dimensions are recomputed
from source definitions, without loading either example's certificate:

| Group and weight | Lengths | Stable dimensions | Finite dimensions | Identity dimensions |
|---|---|---|---|---|
| Sp(3), `(3,3,5,0,0)` | 8, 9, 10 | 2624, 2870, 1455 | 2559, 2689, 1281 | 65, 181, 174 |
| Sp(4), `(3,3,7,0,0)` | 10, 11, 12 | 11419, 11627, 5699 | 11352, 11439, 5516 | 67, 188, 183 |

The screen retains intervals `[0,174]` and `[0,183]` for the respective
middle blocks. Their already established one-dimensional fortuitous
quotients are compatible with these intervals. The screen does not use
the known answer `1` to sharpen either endpoint.

## Independent verification

The production character uses beta-number bead moves. The independent
implementation enumerates literal connected Young-diagram rim strips,
rejects every `2x2` square, and computes their row-height signs. It also
rebuilds the entire ordered letter-content enumeration without the
constructor's charge-permutation cache.

The complete replay passes **918 symmetric-character controls**, rebuilds
**740 finite/stable dimension maps**, and checks **all 344 quotient bounds**.
The verifier does not import `screen.py` or its character implementation.
It checks the complete registered domain and all input/output hashes.

Both implementations share the same mathematical inputs: the native
alphabet, the symplectic first fundamental theorem, the Schur branching
rule and the Weyl highest-weight formula. They do not share the gauge
character implementation, content enumeration, highest-weight summation
code or dimension cache. The independent rim-strip implementation is
reused from the public `symplectic_independent_20261204` module; its exact
source hash is pinned in the verification receipt.

| Clean stage | Wall time (ns) | Processor time (ns) | Peak RSS (KiB) |
|---|---:|---:|---:|
| Construction | 24,723,275,015 | 24,698,459,591 | 76,772 |
| Independent reconstruction | 30,212,377,306 | 30,210,630,685 | 81,476 |
| **Sum of both observed stage durations** | **54,935,652,321** | **54,909,090,276** | — |

These are observed standalone stage times, not performance medians or an
end-to-end discovery speedup. Both processes exit with code zero. Python
standard-library arithmetic suffices; the imported repository character
code introduces no floating arithmetic.

## Reproduce

From the repository root, with the public source tree present:

```sh
python -B algorithms/discovery_character_20261205/screen.py --registered-window --out algorithms/discovery_character_20261205/screen.json
python -B algorithms/discovery_character_20261205/independent_check.py --out algorithms/discovery_character_20261205/independent_check.json
```

For a different complete weight, use a fresh output path:

```sh
python -B algorithms/discovery_character_20261205/screen.py --rank 4 --weight 3 3 4 2 1 --out /tmp/sp4_complete_weight_screen.json
```

The generic interface enforces `N>=3`, so it cannot initiate new
Sp(1)/SU(2)/SO(3) scans. It accepts all native dominant flavour weights;
the displayed mixed-flavour example is not replaced by a single-flavour
or BMN sector. All cochain dimensions, zero bounds and unresolved
intervals are explicit in the output.

Reruns naturally produce new timing fields and output hashes. The verifier
checks the report supplied to that invocation; the published `RUN.json`
authenticates the original retained execution rather than promising
identical elapsed times.
