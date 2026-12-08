"""Record full-rank Cartan coefficient minors of the native trace representatives."""
import argparse
import gzip
import json
from math import lcm
from pathlib import Path
from zipfile import ZipFile

from flint import nmod_mat

from cartan_dressings import Diagonal, PRIME, coefficient_rows
from low_levels import native
from weight_columns import classes


def minors(n, record):
    cartan = Diagonal(n, record['weight'])
    rows = []
    for (length, parity), vectors in classes(record).items():
        images = []
        for vector in vectors:
            scale = lcm(*(int(c.q) for c in vector.values()))
            images.append(cartan.expression({w:int(scale*c) for w,c in vector.items()}))
        keys = coefficient_rows(images, len(vectors))
        if len(keys) != len(vectors):
            raise ArithmeticError(('Cartan restriction has a kernel or the prime loses rank',
                                   record['weight'], length, parity))
        det = int(nmod_mat([[f.get(k, 0) % PRIME for f in images] for k in keys], PRIME).det())
        if not det:
            raise ArithmeticError('Singular coefficient minor')
        rows.append(dict(length=length, parity=parity, cohomology=len(vectors), cartan=len(keys),
                         coordinate_monomials=keys, determinant=det))
    cartan.trace.cache_clear()
    cartan.word.cache_clear()
    return dict(weight=record['weight'], colours=n, rows=rows)


def run(repository, archive):
    native(repository)
    result = {}
    with ZipFile(archive) as z:
        scope = json.loads(z.read('level.json'))
        diagonal = set(scope.get('diagonal_members', []))
        for entry in sorted(scope['representatives'], key=lambda r:r['member']):
            name = entry['member']
            if name not in diagonal:
                result[name] = minors(scope['colours'], json.loads(z.read(name)))
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository', type=Path, required=True)
    p.add_argument('--archive', type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    args = p.parse_args()
    result = run(args.repository.resolve(), args.archive)
    encoded = (json.dumps(result, separators=(',',':'))+'\n').encode()
    if args.out:
        args.out.write_bytes(gzip.compress(encoded, mtime=0))
    elif gzip.decompress(args.verify.read_bytes()) != encoded:
        raise ArithmeticError('Native Cartan coefficient minors differ')
