# Exact mixed-degree cancellation in the complete native maps

[`coupling_audit.py`](coupling_audit.py) reads the already constructed full
native packets. It performs exact FLINT rational row reduction and exact
integer rank/nullspace calculations, independently of the constructor's
GMP sparse rank backend. Every input file is authenticated against its
constructor receipt. The machine record is
[`COUPLING_REVIEW.json`](COUPLING_REVIEW.json).

Both tasks are `Sp(3)` at source length `7`. Their complete source has
degrees `3` and `5`, and both degrees map to outgoing degree `4`.

| Native weight | Degree-3 source dimension | Degree-5 source dimension | Degree-3 image rank | Degree-5 image rank | Joint image rank | Intersection of the degree images |
|---|---:|---:|---:|---:|---:|---:|
| `(2,2,3,1,0)` | 187 | 24 | 59 | 24 | 59 | `59+24-59=24` |
| `(2,2,2,2,0)` | 128 | 38 | 59 | 36 | 61 | `59+36-61=34` |

The complete stable kernels therefore have dimensions

```text
(2,2,3,1,0): 187+24-59 = 152;
(2,2,2,2,0): 128+38-61 = 105.
```

Solving the two source degrees separately would instead count only

```text
(187-59)+(24-24) = 128;
(128-59)+(38-36) = 71.
```

It would miss exactly `24` and `34` independent closed combinations.
This explains why evaluation can be blocked by degree while the
differential kernel must retain the complete joint matrix.

## Literal integer cancellation witnesses

Rows below are zero-based indices in the corresponding complete length-7
basis in `formal_complex.json.gz`. No basis or normalization is changed.

For `(2,2,3,1,0)`:

```text
Q0(source row 61 - source row 62 - source row 187) = 0.
```

Rows `61,62` have degree `3`; row `187` has degree `5`. The first two
rows' combined image has four nonzero literal native trace terms. The
last row cancels those four terms exactly.

For `(2,2,2,2,0)`:

```text
Q0(source row 14 - 3 * source row 129) = 0.
```

Row `14` has degree `3`; row `129` has degree `5`. Both degree
contributions have two nonzero literal trace terms and cancel exactly.

The audit constructs these witnesses from a nullspace on independently
chosen exact bases of the degree images. It then checks the full integer
native-word dictionaries directly. The exact rank calculation certifies
the entire intersection dimension; the displayed witness is one explicit
member.

## The same intersection dimensions hold at finite rank

The finite-image minors have ranks `59` and `61`, equal to the complete
rational stable-image ranks. Specialization is therefore injective on
each complete stable image. It preserves the image subspaces of each
degree and their intersections. Thus the finite image intersections also
have dimensions `24` and `34`.

These are cancellations between ordinary complete cochains. Both full
fortuitous quotients are zero, as separately certified by their complete
relative-image calculations. The coupling witnesses are not new
fortuitous classes or primitive generators.

## Reproduction

Pass the two authenticated packet directories to the audit:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -B algorithms/discovery_mixed_20261205/coupling_audit.py --packet /path/to/sp3-w2-2-3-1-0-y7 /path/to/sp3-w2-2-2-2-0-y7 --output /tmp/coupling-review.json
```

The recorded audit took `182490048` ns wall time and `182111029` ns
parent CPU time, with `71168` KiB peak parent RSS. These are the observed
audit costs, not a discovery performance comparison.
