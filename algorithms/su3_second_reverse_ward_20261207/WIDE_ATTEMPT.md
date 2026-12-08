# Wide degree-twelve targets: exact census, unfinished native solve

The complete cochain census below is exact. The native differential solve
was **intentionally stopped before its 900-second ceiling**; it did not
produce a rank or a Cartan-kernel certificate. This was an exploratory
calculation, not a scored Pro trial.

Only the first ordinary highest weight, `(7,5,0,0,0)` at length nine, was
started. The original wrapper queued two further weights automatically.
It was interrupted to prevent those weights from starting and to finish
the publication of the separately completed results. The exec session
closed with status 130 after SIGINT. No all-length native run was started.

The interruption was observed at `2026-12-07T16:16:45.808606+00:00`.
Launch followed the timestamped verification edit at
`2026-12-07T16:06:33.934369+00:00`; hence elapsed time was strictly below
`611.874237` seconds, and therefore below 900 seconds. The original
wrapper did not persist its monotonic start time, so no exact elapsed
duration is asserted. The pinned driver sets `VERB=0`; no intermediate
native stage or partially completed rank was reported.

## Exact remaining spaces

The three Taylor diagrams are `(7,5)`, `(6,6)`, and `(6,5,1)`. The following
dimensions include both charge-conjugation parities; every separate
parity count is retained in `data/wide-target-cochains.json`.

| Length | `(7,5)` | `(6,6)` | `(6,5,1)` |
|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 |
| 2 | 2 | 0 | 0 |
| 3 | 24 | 9 | 11 |
| 4 | 207 | 83 | 198 |
| 5 | 798 | 297 | 1071 |
| 6 | 1706 | 632 | 2954 |
| 7 | 2081 | 819 | 4479 |
| 8 | 1487 | 629 | 3890 |
| 9 | 630 | 267 | 1935 |
| 10 | 153 | 57 | 534 |
| 11 | 17 | 8 | 73 |
| 12 | 1 | 2 | 3 |

The ordinary highest weights `(7,5,0,0,0)` and `(6,6,0,0,0)` each contain
their corresponding single diagram. The ordinary highest weight
`(6,5,1,0,0)` contains exactly the three displayed diagrams, each once.
Its adjacent cochain dimensions at lengths eight, nine, and ten are
therefore `6006`, `2832`, and `744`.

These counts do not decide classical cohomology. In particular, the
seven-slot Ward calculation does not settle every lower-length wide
channel: at target length `Y`, the relevant active-input bound is
`16-Y`. No all-length or order-two vanishing claim is made here.

## Provenance and exact character replay

The calculation used the native public checkout at
`0b2e1a6724361fb2666089bfbe0c1a36a23d48a1` and the five character/driver
files from results commit `028b732b4ff4dbeb597c149ba5379ec0e0d13496`.
The results checkout advanced concurrently; those five imported files
were checked byte-identical against the launch commit afterward.
`data/wide-target-attempt.json` records all eleven native input hashes,
the five driver hashes, the native character-engine hash, the command
arguments, the stopping status, and the cochain-file hash.

Run from the results repository root, setting `NATIVE_ROOT` to the public
native checkout at the stated commit. This replays every cochain count,
both parities, and all three ordinary highest-weight decompositions:

```bash
export NATIVE_ROOT=/path/to/quantum-lifts-native-checkout
python - "$NATIVE_ROOT" <<'PY'
from hashlib import sha256
import json
from pathlib import Path
import sys

repository = Path(sys.argv[1]).resolve()
package = Path('algorithms/su3_second_reverse_ward_20261207')
drivers = Path('algorithms/su_full_jet_census_20261206')
receipt = json.loads((package/'data/wide-target-attempt.json').read_text())
for name, expected in receipt['launch_driver_sha256'].items():
    assert sha256((drivers/name).read_bytes()).hexdigest() == expected
engine = receipt['native_character_engine']
assert sha256((repository/engine['path']).read_bytes()).hexdigest() == engine['sha256']
sys.path.insert(0, str(drivers.resolve()))
from rotation_minors import native_inputs
assert native_inputs(repository)[1] == receipt['native_source_sha256']
from cochain_dimensions import colour_traces
from polarized_cochains import polarized_column
from degree_eleven_rotations import rotation_character
from schur_characters import partitions
colour = colour_traces(repository)
from exact_dims import character
actual = []
for shape in ((7,5), (6,6), (6,5,1)):
    rows = []
    for length in range(1,13):
        values = polarized_column(3, shape, length, colour, character)
        rows.append(dict(length=length, negative=values[-1], positive=values[1]))
    actual.append(dict(diagram=list(shape), cochains=rows))
stored = package/'data/wide-target-cochains.json'
assert sha256(stored.read_bytes()).hexdigest() == receipt['cochain_census_sha256']
assert actual == json.loads(stored.read_text())
shapes = [s for s in partitions(12) if len(s) < 3 or s[2] <= 3]
for row in receipt['ordinary_weight_decomposition']:
    expected = {tuple(s): 1 for s in row['diagrams']}
    assert dict(rotation_character(tuple(row['weight']), shapes)) == expected
print('All 72 parity counts and all three decompositions reproduced.')
PY
```

## Single-weight resumption

After the hash and character replay, the following Linux command starts
only the unfinished first weight. It uses the exact seed and native
normalization of the stopped attempt. The legacy source filename does
not select the gauge group; the final argument explicitly selects SU3.
The timeout terminates the process group, with a ten-second forced-exit
grace period. An interrupted output retains the `.part` suffix and must
not be treated as a certificate.

```bash
BUILD_DIR=$(mktemp -d)
trap 'rm -rf "$BUILD_DIR"' EXIT
NATIVE_DRIVER="$NATIVE_ROOT/algorithms/dual_singlets_20261118/taylor_hooks"
c++ -O3 -std=c++17 -I "$NATIVE_DRIVER/native" \
  "$NATIVE_DRIVER/su2_cartan_kernel.cpp" -o "$BUILD_DIR/cartan_kernel"
if PAR_THREADS=1 timeout --signal=TERM --kill-after=10s 900s \
  "$BUILD_DIR/cartan_kernel" 0 0 0 7 5 9 1000003 330731222 SU3 \
  > wide-7-5-length9.json.part 2> wide-7-5-length9.log
then
  mv wide-7-5-length9.json.part wide-7-5-length9.json
else
  STATUS=$?
  printf 'Unfinished native solve; exit status %s\n' "$STATUS"
fi
```

No native frame was serialized in the original attempt. This resumes the
research calculation by restarting its deterministic first solve; it
does not claim to resume an unavailable in-memory elimination checkpoint.
Any completed result still requires the full character comparison and
native-minor review. A positive finite-field residual alone would not
prove a positive rational Cartan kernel.
