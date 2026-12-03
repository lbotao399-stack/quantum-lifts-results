# Fresh SO(12), level 42 source and complete-tail replay

## Result

The public native SO(12) three-loop chain calculation was rebuilt from its
endpoint prescriptions. Its complete first-correction fit and normalized
terminal coefficient are reproduced exactly:

```
Gamma(Q1 x0) = 374400 Gamma(Tail14) - 187200 Gamma(Tail146);
all 121 coordinate residuals = 0;
-5072270477230080000 / 152882380800 = -33177600.
```

The source has 89 nonzero coordinates. Each reconstructed tail has 121.
The lower trace-factor coordinates are included; the check is not limited
to the old factor-seven chart.

| Trace factors | Source nonzero coordinates | Each full tail |
|---|---:|---:|
| 5 | 5 | 5 |
| 6 | 30 | 30 |
| 7 | 54 | 54 |
| 8 | 0 | 32 |

The 32 factor-eight terms cancel exactly in the displayed tail combination.
An independently implemented standard-library rational check verifies all
121 coordinates and a nonzero two-column minor `8388608/27`; the two tail
vectors are therefore independent over the rationals.

## Authenticated public inputs

Repository: `lbotao399-stack/quantum-lifts-results`.

Pinned commit: `e1d184d388c588c0a5a825a19ecbca4e24427242`.

Path: `reviews/dot-orthogonal-d3/so12-j42-replay.tar.gz.b64`.

Decoded archive SHA256:
`fd0f6d814f0d601b25df7b80715e7e67b9d9da674b7bfa8a5e938bc636ca152d`.

All 25 members listed by the archive's manifest were checked before running
its public code. The raw endpoint files were generated in a separate working
copy; archived receipts were retained for exact comparison.

## Fresh calculations

Both C++ endpoint emitters were recompiled. Thirteen disjoint source
partitions and thirteen partitions for each of the two tails were rebuilt.
The retained accepted-matching counts were:

| Circuit | Fresh accepted matchings |
|---|---:|
| Original source | 288092160 |
| Tail14 | 6609600 |
| Tail146 | 12513792 |

The partitions fix the determinant's first row to each of the thirteen
columns in turn. The full relation remains the complete signed Gram
determinant. The emitter truncation is only the projection sufficient for
the subsequent readout: at least four source trace factors, and all even
tail factors with at least five factors. The one-loop contraction raises
the trace-factor count by at most one, while the relevant first-correction
readout vanishes below five factors. The full tail replay expressly retains
the factor-five and factor-six terms.

The first homotopy retained 192 source words, 2187 primitive words and 958
active primitive words. The alternate homotopy retained the same 192 source
words, with 1639 primitive words and 978 active primitive words. Both
executions checked every retained classical coefficient in `Q0 H = 2 R`.
They produced identical complete moment vectors and identical terminal
coefficients. Their projector scale is `298598400`; the complete native
denominator is `152882380800`.

The raw operator-order controls were also rerun. They compare the two
orders of the six odd returns and the one-loop action as complete raw
coefficient maps on three public test inputs, including two nonzero tests.
These are controls, not a replacement for an abstract intertwining proof.

The full native replay took 162.974 seconds in this session. This includes
reuse of two freshly generated pilot partitions; every raw partition hash,
accepted count and execution stage is preserved in
`fresh_replay_progress.json`. The supplied replay driver regenerates all
partitions directly and does not rely on those pilots.

## Earlier-page limitation

The archive's lower-page target and finite-covector construction rely on
historical data from 304 singlet Gram seeds. `fit_zeta.py` was rerun and its
stored dependencies, rational pivot coefficients and row hashes passed.
Those 304 seed geometries were **not** freshly regenerated in this audit.
Accordingly, this package freshly confirms the native source, complete
first correction, alternate-homotopy result and numerical third coefficient.
It is not presented as a new independent proof of the complete earlier-page
SO(12) quotient. The fully audited principal example in the accompanying
review is SO(11).

## Reproduction

Requires Python 3.12 or newer, Node.js and a C++17 compiler. The source
archive is included as base64 text. All member hashes are checked, the
archive is extracted locally and the emitters are rebuilt automatically.

```bash
python3 replay_fresh.py
python3 independent_tail_check.py
```

`independent_tail_check.py` uses only Python's standard library and imports
none of the upstream projection or linear-solver routines. Its recorded
result is `independent_tail_check.json`.
