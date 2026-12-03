"""Common exact finite-complex format. Group-specific construction is in adapters.

Rows are source vectors; rational entries are [column, numerator, denominator].
The frame digest binds a complete ordered basis, its grading and conventions.
"""
from fractions import Fraction
from pathlib import Path
import gzip
import hashlib
import json


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def file_digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    path = Path(path)
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == '.gz' else data)


def write(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = (json.dumps(value, sort_keys=True, separators=(',', ':'))+'\n').encode()
    path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == '.gz' else data)


def sparse(values):
    if isinstance(values, dict):
        items = sorted(values.items())
    else:
        items = enumerate(values)
    answer = []
    for index, value in items:
        value = Fraction(str(value))
        if value:
            answer.append([int(index), value.numerator, value.denominator])
    return answer


def decode(values, dimension):
    result = {}
    for entry in values:
        assert isinstance(entry, list) and len(entry) == 3, 'rational triple'
        index, numerator, denominator = entry
        assert all(type(x) is int for x in entry), 'integer rational data'
        assert 0 <= index < dimension and index not in result, 'coordinate coverage'
        assert denominator > 0 and numerator != 0, 'canonical nonzero rational'
        value = Fraction(numerator, denominator)
        assert (value.numerator, value.denominator) == (numerator, denominator), 'reduced rational'
        result[index] = value
    return result


def combine(vector, rows):
    result = {}
    for index, coefficient in vector.items():
        for column, value in rows[index].items():
            result[column] = result.get(column, Fraction(0)) + coefficient*value
    return {column: value for column, value in result.items() if value}


def frame_id(package, space):
    return digest({'field': package['field'], 'group': package['group'],
                   'conventions': package['conventions'],
                   'grading_axes': package['grading_axes'],
                   'grade': space['grade'], 'basis': space['basis'],
                   'native_input_fingerprint': digest(package['inputs']),
                   'recipe_dictionaries': {key:package[key] for key in
                     ('word_dictionary','product_generators','product_recipes')
                     if key in package}})


def bind(package):
    for space in package['spaces']:
        space['frame'] = frame_id(package, space)
    spaces = {space['id']: space for space in package['spaces']}
    for differential in package['maps']:
        differential['source_frame'] = spaces[differential['source']]['frame']
        differential['target_frame'] = spaces[differential['target']]['frame']
    for record in package['cycles']+package['duals']:
        record['frame'] = spaces[record['space']]['frame']
    return package
