"""Extract one complete new level after comparing every earlier charge with its released archive."""
import argparse
from contextlib import contextmanager
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

from frontier import blocks
from low_levels import save


def level_members(colours, through, first):
    return {f'su{colours}/' + '-'.join(map(str, row[2:7])) + '.json'
            for row in blocks(colours, through) if row[1] >= first}


@contextmanager
def output_archive(destination):
    with TemporaryDirectory(dir=destination.parent) as directory:
        temporary = Path(directory) / 'level.zip'
        yield temporary
        temporary.replace(destination)


def extract(lower, full, colours, level, out):
    if level < 2:
        raise ValueError('Expected a positive physical level with an earlier archive')
    old = level_members(colours, level-1, 0)
    new = level_members(colours, level, level)
    with output_archive(out) as temporary, ZipFile(lower) as base, ZipFile(full) as complete:
        for archive, expected in ((base, old), (complete, old | new)):
            names = archive.namelist()
            if len(names) != len(set(names)) or set(names) != expected | {'levels.json'}:
                raise ValueError('The archived charge inventory is incomplete or duplicated')
        for name in old:
            if base.read(name) != complete.read(name):
                raise ArithmeticError('A previously released charge certificate differs at ' + name)
        summaries = json.loads(complete.read('levels.json'))
        if summaries[:-1] != json.loads(base.read('levels.json')) or summaries[-1]['level'] != level:
            raise ArithmeticError('The earlier level totals differ')
        with ZipFile(temporary, 'w') as delta:
            for name in sorted(new):
                delta.writestr(complete.getinfo(name), complete.read(name),
                               compress_type=ZIP_DEFLATED, compresslevel=7)
            save(delta, 'levels.json', summaries[-1:])
            save(delta, 'extension.json', dict(colours=colours, level=level, new_charges=len(new),
                 base_sha256=sha256(lower.read_bytes()).hexdigest(), full_sha256=sha256(full.read_bytes()).hexdigest()))


def restore(lower, extension, colours, level, out):
    with output_archive(out) as temporary, ZipFile(lower) as base, ZipFile(extension) as delta:
        old = level_members(colours, level-1, 0)
        new = level_members(colours, level, level)
        scope = json.loads(delta.read('extension.json'))
        if (scope['colours'], scope['level'], scope['new_charges'], scope['base_sha256']) != (
                colours, level, len(new), sha256(lower.read_bytes()).hexdigest()):
            raise ValueError('The extension was constructed on a different base')
        for archive, expected in ((base, old | {'levels.json'}), (delta, new | {'levels.json', 'extension.json'})):
            if len(archive.namelist()) != len(expected) or set(archive.namelist()) != expected:
                raise ValueError('Wrong member inventory')
        earlier = [name for name in base.namelist() if name != 'levels.json']
        latest = sorted(new, key=lambda name: tuple(map(int, Path(name).stem.split('-'))))
        with ZipFile(temporary, 'w') as combined:
            for archive, names in ((base, earlier), (delta, latest)):
                for name in names:
                    combined.writestr(archive.getinfo(name), archive.read(name),
                                      compress_type=ZIP_DEFLATED, compresslevel=7)
            save(combined, 'levels.json', json.loads(base.read('levels.json')) + json.loads(delta.read('levels.json')))
        if sha256(temporary.read_bytes()).hexdigest() != scope['full_sha256']:
            raise ArithmeticError('The restored archive differs from the independently reviewed calculation')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base', type=Path, required=True)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--full', type=Path)
    inputs.add_argument('--extension', type=Path)
    p.add_argument('--colours', type=int, choices=(3,4), required=True)
    p.add_argument('--level', type=int, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    if a.full is None:
        restore(a.base, a.extension, a.colours, a.level, a.out)
    else:
        extract(a.base, a.full, a.colours, a.level, a.out)
