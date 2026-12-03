"""Export the complete uncorrected second-dual inverse support at SO13."""
from pathlib import Path
import argparse
import gzip
import json
import sys

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source-dir', type=Path, required=True)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()
source = args.source_dir.resolve()
sys.path.insert(0, str(source))
from orthogonal_glueball_second_pair import S, first_score, predecessors
from orthogonal_glueball_first_pair import PHI, GHOSTS

case = json.loads(gzip.decompress((source / 'orthogonal_glueballs/so11_j36/second.json.gz').read_bytes()))['cases']['13']
first = {word: first_score(13, word) for word in predecessors([(S,) * 7]) if first_score(13, word)}
upper = predecessors(first)
assert len(first) == 13
assert len(upper) == 432
stored = {tuple(map(tuple, word)): value for word, value in case['dual']['scores']}
rows = []
for word in upper:
    encoded = tuple(tuple((PHI + GHOSTS).index(letter) for letter in trace) for trace in word)
    rows.append([encoded, stored.get(encoded, '0')])
assert sum(value != '0' for _, value in rows) == 251
args.out.write_text(json.dumps(rows) + '\n')
print('Exported complete432 native second-dual candidates,251 nonzero and181 zero.')
