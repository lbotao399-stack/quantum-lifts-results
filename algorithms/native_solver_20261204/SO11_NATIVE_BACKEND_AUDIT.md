# Independent audit of the optional SO11 original-Pfaffian backend

Audit date: 2026-12-04 (Asia/Shanghai). Reviewer: the separate
`physics_rule` agent, which did not author this backend or the SO11 solver.

**Code-level conclusion:** the pinned backend exactly implements the original
ordered trace-log recurrence on the registered SO11 source and relation
catalogs. It can reconstruct every source coefficient without overflow and
without using the production marked cyclic-tiling reduction. This audit does
not replace the complete execution receipt: all 2,537 source coefficients and
every other independent-checker stage must still be executed. The original
Python checker is unchanged.

## Exact files reviewed

| File | SHA256 |
|---|---|
| `so11_pfaffian_native.cpp` | `5161646398e5c8d2a8fc8de60b20391ee7f08ef388691c80f88d41fc1fe5db57` |
| `so11_pfaffian_native.py` | `584314189adf96362754e2c4dac2c78493e391d6cfff36c2be076962bb671066` |
| Original `orthogonal_glueball_first_pair.py` | `eeb6d6d3acb94df435bbac3424c695abcd82156c569e2c9aa37be5676f553033` |
| Original `orthogonal_glueball_second_sources.py` | `1f25619a6697c3d216108489eb1628051274c170fd3a334d48db2de07590d770` |
| Original `orthogonal_glueball_adjoint_replay.py` | `b36caded4b114003200ba714fd74bdbe9500cb5bd727c2ea5429de45aecc6bb0` |
| Original `orthogonal_glueball_relation_span.py` | `40997f62dd07641b0450fcd445eab774fe6f6c71ca7e034a0c27ace1eaab6e1f` |

The original definitions are the public, code-only inputs at commit
`9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`, under
`algorithms/dual_singlets_20261118`. No archived source vector, dual, selected
minor, or coefficient table is an input to the native recurrence.

The finite relation catalogs inspected here are regenerated from the
specifications in these output packets:

| Packet | SHA256 | Catalogs inspected |
|---|---|---:|
| `generated-correction-relations.json` | `3560268e049e6338952e7babd48bad15c2e3c5ce2f771104f962f126458a1913` | 56 |
| `generated-lower-relations.json` | `776a7aa1aa46eb9a0bab98a3b56bbffc5c772dd7d4ba597be95fdc6c01786af0` | 29 |

These two hashes agree in the `so11-new-correctness-v2`,
`so11-complete-draft`, and `so11-reference-correctness` run directories.
Only catalog definitions were inspected to establish the bounds below;
their saved numerical coefficients were not used to derive a bound.

## Recurrence and normalization

The original `Relation.raw` state is
`(start, end, mask, weight, used, count)` at an ordered word offset. The C++
implementation retains every one of these entries. It starts with the two
diagonal auxiliary endpoints, includes every matching catalog tile and
matrix entry, applies the same marker-disjointness and scalar-divisor tests,
and adds the same exterior sign. A tile advances the offset by its full
length and increments `count` by one.

At the final offset, both implementations retain exactly `start == end`.
The wrapper adds the exact rational contribution

```python
Fraction((-1) ** (count + 1) * coefficient, 2 * count)
```

for each closed integer state. Thus the original
`1/2 Tr log(1+A)` factor is unchanged. The native patch changes only
`Relation.raw` and context cleanup. The original `Relation.trace`,
`Relation.product`, `Relation.finish`, and `Relation.coefficient` retain all
dihedral presentations, their native signs, the final marker-order sign,
and repeated-trace factorial denominators. Subsequent products and sums use
Python integers and `Fraction`; no fixed-width rational arithmetic is used.

Neither native file imports `so11_pfaffian.CyclicRelation`. The C++ state
contains the explicit tile count which the production marked-tiling method
eliminates. It neither chooses a tile containing position zero nor divides
out cyclic multiplicities. The common catalogs and auxiliary matrices are
the declared mathematical input, not a shared evaluation shortcut.

## Packed-state and scalar-code proof

The packed state is

```text
(weight << 17) | (mask << 9) | (used << 7)
    | (count << 2) | (start << 1) | end
```

The disjoint widths are 27, 8, 2, 5, 1, and 1 bits, respectively. The result
therefore uses at most 44 bits. Every tile has positive length. At an offset
strictly below a word length at most 31, `count <= offset <= 30`; its next
value is at most 31. No count increment overlaps the `used` field. The final
right shift by two and the output masks recover the same four polynomial
indices and tile count.

Marker indices are at most seven, so the C++ exterior-sign shifts are at
most eight. The source has scalar base-eight digits at most three and tile
digits at most one. The 56 correction and 29 lower-relation catalogs have
scalar digits at most two and tile digits at most two. Hence each attempted
digit addition is at most four: no carry can change a different scalar
exponent. The original membership test in `project.divisors` is therefore
preserved exactly. Even before membership testing, adding two admitted
27-bit codes is less than `2^28`, so the unsigned addition itself is safe.

The hardened Python wrapper calls `operator.index` and checks every field
before narrowing through `ctypes`. It checks word letters in `[0,5)`, tile
lengths in `[1,3]`, evaluated word lengths in `[1,31]`, all packed-field
ranges, and coefficients in `[-2^63,2^63)`. The independent checker requires
assertions to be enabled. In the inspected catalogs the largest absolute
entry coefficient is only eight.

## Absolute accumulator bound

The following positive recurrence bounds the total absolute path weight
at every offset; it is stronger than merely checking the final answer.
For each tile length and used-marker value, first take the maximum over
matching raw words and the incoming auxiliary endpoint of the sum of
absolute catalog/matrix coefficients. Then discard all exterior-mask and
scalar-divisor pruning, while retaining used-marker disjointness. Start
with mass two, for the two initial diagonal endpoints. Each positive path
majorizes the corresponding signed native contribution, including every
partial sum in an accumulator.

This is the exact audit routine used on each regenerated catalog:

```python
from collections import defaultdict

def accumulator_bound(relation, MATRICES, maximum_length):
    branches = defaultdict(int)
    for word, entries in relation.catalog.items():
        per_word = defaultdict(int)
        for matrix, mask, weight, used, coefficient in entries:
            for start, end, entry in MATRICES[matrix]:
                per_word[len(word), used, start] += abs(coefficient * entry)
        for (length, used, start), value in per_word.items():
            branches[length, used] = max(branches[length, used], value)

    bounds = [defaultdict(int) for _ in range(maximum_length + 1)]
    bounds[0][0] = 2
    for offset in range(maximum_length + 1):
        for used, value in list(bounds[offset].items()):
            for (length, tile_used), coefficient in branches.items():
                if not (used & tile_used) and offset + length <= maximum_length:
                    bounds[offset + length][used | tile_used] += value * coefficient
    return max(sum(row.values()) for row in bounds)
```

The source was instantiated by the original `source_relation()`. All 56
correction catalogs were instantiated by original `specs(6)` and
`Relation(6, spec)`, keeping exactly `pf_degree > 11`. All 29 lower catalogs
were instantiated by original `determinant(6, record['spec'])`, for every
entry of the hash-pinned lower packet.

| Complete catalog set | Bound through length 15 | Bound through length 31 |
|---|---:|---:|
| Degree-15 source | 65,536 | 4,294,967,296 |
| All 56 correction relations | 2,031,616 | 536,870,912,000 |
| All 29 lower relations | 227,213,312 | 74,221,329,842,176 |

All are strictly below `2^63 = 9223372036854775808`. For the source, every
letter has at most two outgoing auxiliary transitions, each of absolute
weight one; the first table entry is exactly `2 * 2^15 = 65536`.

As an explicit check on the largest length-15 relation bound, lower catalog
17 has branch maxima `(length, used): coefficient` equal to
`(1,0):2`, `(2,1):5`, `(2,2):66`. Its zero-, one-, and two-marked-tile
contributions give

```text
2*2^15
  + 2*14*5*2^13
  + 2*14*66*2^13
  + 2*13*12*5*66*2^11
= 65536 + 1146880 + 15138816 + 210862080
= 227213312.
```

The implementation additionally forms signed products in `__int128` and
checks every stored coefficient sum before conversion to `int64_t`.
Even two arbitrary admitted signed 64-bit factors have product magnitude
at most `2^126`; adding one signed 64-bit stored accumulator still fits
signed 128-bit arithmetic. Matrix and exterior factors are only `+1` or
`-1`. An out-of-range stored result raises an error and cannot be accepted.

## Complete execution and provenance requirements

The optional backend changes no source enumeration or independent
position-table inversion. `verify_source_contraction` independently
constructs the entire parent set, verifies its complete set of contraction
rows, and rebuilds each source coefficient before comparing the full
coordinate reconstruction and third pairing. Retaining that function
unchanged preserves all 2,537 rows; a 56-relation control receipt alone is
not a source verification receipt.

The historical 56-row/14,448-entry control receipt authenticates wrapper
hash `0f8a8606fda2765d1034edebd747d561315c8d6fd2615573d3b2cb64975c1f4f`.
The current wrapper adds pre-`ctypes` validation and has the different hash
listed above. Keep that historical receipt unchanged and use separate
start/end file pins for the complete current-wrapper execution. This audit
does not relabel the old receipt as a check of the hardened file.

Install the adapter before constructing the verifier's `Relation` objects,
and construct each complete catalog before its first `raw` call. The
registered constructors meet both conditions. Explicit `Relation.clear()`
frees its native context. No concurrent threads mutate a context in the
registered verifier process.

This supplemental code audit contributes zero scientific points and makes
no performance claim. It does not modify the verified Sp3 code or packet.
