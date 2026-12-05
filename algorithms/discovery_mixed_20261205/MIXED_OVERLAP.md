# Complete mixed-flavour cohomology with a nonzero stable kernel

The independently reviewed `Sp(3)` packets at native weight
`(3,2,3,1,0)`, source lengths `7` and `8`, have **literally identical**
complete length-eight bases, including the order of their fermion-degree
pieces. Their overlapping maps therefore give an actual complete
cohomology calculation without assuming stable acyclicity.

[`review_mixed_overlap.py`](review_mixed_overlap.py) authenticates both
complete independent reviews, their bounded execution records, and every
reviewed packet file. It also checks all **272** outgoing derivatives of
the complete terminal length-nine basis using the separate literal `Q0`
implementation. Every derivative is zero. Each nonconstant native letter
has positive total charge and the total charge is `9`, so length `10` is
impossible; separate finite and stable character checks both return zero.
The exact receipt is [`MIXED_OVERLAP.json`](MIXED_OVERLAP.json).

## Complete dimensions and maps

| Space or map | Stable | Finite Sp(3) | Finite identity kernel |
|---|---:|---:|---:|
| Length-seven source dimension | 1957 | 1957 | 0 |
| Length-seven outgoing rank | 865 | 865 | 0 |
| Length-eight source dimension | 1170 | 1150 | 20 |
| Length-eight outgoing rank | 272 | 257 | 15 |
| Length-nine source dimension | 272 | 257 | 15 |
| Length-nine outgoing rank | 0 | 0 | 0 |

All displayed map ranks are over the rationals. The independent review
of the length-seven modular packet proves rank equality by saturation;
an unsaturated modular lower bound is not used as an equality.

The complete length-eight cohomology dimensions are

```text
stable H8   = 1170 - 865 - 272 = 33;
finite H8   = 1150 - 865 - 257 = 28;
identity H8 =   20 -   0 -  15 =  5.
```

At the next length,

```text
identity H9 = (272 - 257) - 15 - 0 = 0.
```

## Exact specialization sequence

The complete length-seven fortuitous quotient is zero, so its connecting
map into length-eight identity cohomology has zero image. Identity
cohomology at length nine also vanishes. The long exact cohomology
sequence therefore restricts to a short exact sequence with dimensions

```text
0 -> 5 -> 33 -> 28 -> 0,
```

and successive map ranks

```text
0, 5, 28, 0.
```

Thus exactly **five stable cohomology classes vanish under finite-rank
specialization**, and the specialization map onto the **28-dimensional
finite cohomology is surjective**. Every finite class has a stable closed
lift. The complete length-eight fortuitous quotient is consequently
zero, even though both stable and finite ordinary cohomology are
nonzero.

These statements concern classical specialization in the full native
mixed-flavour complex. A stable closed lift is not a quantum survival
certificate, and no primitive-generator or score claim is made here.

## Reproduction

Run on the two complete packet directories under their common parent:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -B algorithms/discovery_mixed_20261205/review_mixed_overlap.py --packet-root /path/to/supplement --output /tmp/mixed-overlap.json
```

The output authenticates the packet and reviewer hashes, records the
literal terminal checks, and derives the dimensions from the independently
certified ranks. The recorded overlap audit took `1852180836` ns wall
time. It performs no new search and is not a discovery speed benchmark.
