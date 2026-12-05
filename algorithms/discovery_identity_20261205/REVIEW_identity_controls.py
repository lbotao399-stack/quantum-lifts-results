#!/usr/bin/env python3
"""Independent decisive replay of the two frozen small identity controls.

The identity producer, its Pfaffian generator and its row reducer are not
imported. Pairings use crossing parity; differential and canonical signs use
the separately established literal implementation. This checker deliberately
accepts only the already registered small control, not a new discovery task.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import gzip
import hashlib
import importlib.util
import json
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))
import sp3_verify as literal
from flint import fmpz_mat, nmod_mat

CHARACTER = ROOT / 'algorithms/discovery_character_20261205/independent_check.py'
spec = importlib.util.spec_from_file_location('identity_review_characters', CHARACTER)
characters = importlib.util.module_from_spec(spec)
spec.loader.exec_module(characters)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    data = Path(path).read_bytes()
    return json.loads(gzip.decompress(data) if str(path).endswith('.gz') else data)


def word(value):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in value)


def row(value):
    return {word(w): int(c) for c, w in value if int(c)}


def combine(rows, coefficients, prime=None):
    result = Counter()
    if isinstance(coefficients, list):
        coefficients = dict(enumerate(coefficients))
    for i, coefficient in coefficients.items():
        for w, value in rows[int(i)].items():
            result[w] += int(coefficient) * value
    if prime:
        return {w: value % prime for w, value in result.items() if value % prime}
    return {w: value for w, value in result.items() if value}


@lru_cache(None)
def matchings(points):
    if not points:
        return ((),)
    first, result = points[0], []
    for i, second in enumerate(points[1:], 1):
        for rest in matchings(points[1:i] + points[i + 1:]):
            result.append(((first, second),) + rest)
    return tuple(result)


def rebuild_minimal(pair_word):
    letters = tuple(letter for trace in pair_word for letter in trace)
    length = len(letters)
    selected = tuple(range(0, 2 * length, 2))
    fixed = tuple((2 * i + 1, 2 * i + 3) for i in range(0, length, 2))
    answer = Counter()
    for variable in matchings(selected):
        crossings = sum(a < c < b < d or c < a < d < b
                        for i, (a, b) in enumerate(variable)
                        for c, d in variable[i + 1:])
        sign = (-1) ** crossings
        edges = variable + fixed
        mates = {}
        for a, b in edges:
            mates[a], mates[b] = b, a
        remaining, cycles, order = set(range(length)), [], []
        while remaining:
            start = 2 * min(remaining)
            incoming, cycle = start, []
            while True:
                vertex = incoming // 2
                assert vertex in remaining
                remaining.remove(vertex)
                order.append(vertex)
                cycle.append(letters[vertex])
                outgoing = incoming ^ 1
                incoming = mates[outgoing]
                sign *= -1 if outgoing > incoming else 1
                if incoming == start:
                    break
            cycles.append(tuple(cycle))
        inversions = sum(a > b and literal.odd(letters[a]) and literal.odd(letters[b])
                         for i, a in enumerate(order) for b in order[i + 1:])
        sign *= (-1) ** inversions
        canonical_sign, canonical = literal.canonical_literal(tuple(cycles))
        if canonical_sign:
            answer[canonical] += sign * canonical_sign
    orientation = (-1) ** len(pair_word)
    return {w: orientation * value for w, value in answer.items() if value}


def exact_contents(weight, length):
    alphabet = []
    for a, b in product(range(weight[0] + 1), range(weight[1] + 1)):
        for mask in range(8):
            theta = tuple(i for i in range(3) if mask & (1 << i))
            charge = (a, b) + tuple(int(i in theta) for i in range(3))
            if 0 < sum(charge) <= sum(weight) - length + 1 and all(v <= bound for v, bound in zip(charge, weight)):
                alphabet.append(((a, b, theta), charge))
    alphabet.sort()
    result = set()

    def visit(first, remaining, left, chosen):
        if left == 0:
            if not any(remaining):
                result.add(chosen)
            return
        if sum(remaining) < left:
            return
        for i in range(first, len(alphabet)):
            letter, charge = alphabet[i]
            if all(v <= bound for v, bound in zip(charge, remaining)):
                visit(i, tuple(bound - v for v, bound in zip(charge, remaining)), left - 1, chosen + (letter,))

    visit(0, tuple(weight), length, ())
    return result


def check(path):
    receipt = load(path / 'receipt.json')
    assert receipt['rank'] == 3 and receipt['weight'] == [3, 2, 3, 1, 0] and receipt['length'] == 8
    assert sha(path / 'identity_packet.json.gz') == receipt['packet_sha256']
    packet = load(path / 'identity_packet.json.gz')
    prime = receipt['prime']
    assert prime == 1000003
    blocks = {tuple(tuple(x) for x in b['skeleton']): b for b in packet['blocks']}
    contents = []
    all_raw, checks = {}, Counter()
    for index, info in enumerate(packet['content_records']):
        content = tuple((a, b, tuple(theta)) for a, b, theta in info['content'])
        contents.append(content)
        counts = Counter(content)
        bosons = tuple(sorted((v for k, v in counts.items() if not literal.odd(k)), reverse=True))
        fermions = tuple(sorted((v for k, v in counts.items() if literal.odd(k)), reverse=True))
        stable = characters.characters.gauge_multiplicity(bosons, fermions, max(8, 3))
        finite = characters.characters.gauge_multiplicity(bosons, fermions, 3)
        assert (stable, finite) == (info['stable_dimension'], info['finite_dimension'])
        assert stable - finite == info['selected_rows'] == info['identity_dimension']
        provenance = packet['provenance'][index]
        assert provenance['content_index'] == index
        key = tuple(tuple(x) for x in provenance['skeleton'])
        full = []
        for j, recipe in enumerate(provenance['recipes']):
            assert recipe['kind'] == 'minimal-pfaffian'
            rebuilt = rebuild_minimal(word(recipe['pair_word']))
            offset = provenance['skeleton_offset'] + j
            stored = row(blocks[key]['raw_rows'][offset])
            projected = {w: v for w, v in rebuilt.items() if len(w) == 4}
            assert stored == (projected if receipt['leading_coordinate_mode'] else rebuilt)
            assert all(tuple(sorted(letter for trace in w for letter in trace)) == content for w in rebuilt)
            all_raw[key, offset] = rebuilt
            full.append(rebuilt)
            checks['raw_coefficients'] += len(rebuilt)
        pivots = list(map(word, info['pivot_words']))
        assert len(full) == len(pivots)
        square = nmod_mat(len(full), len(full), [r.get(w, 0) % prime for r in full for w in pivots], prime)
        determinant = int(square.det()) if full else 1
        assert determinant == info['unit_minor_determinant'] and determinant
        checks['raw_minors'] += bool(full)
    assert len(contents) == len(set(contents))
    assert set(contents) == exact_contents(receipt['weight'], 8)
    modular_highest, exact_highest = [], []
    for key, block in sorted(blocks.items()):
        rows = [all_raw[key, i] for i in range(len(block['raw_rows']))]
        raising = [{(op, w): v for op in (1, 2, 3)
                    for w, v in literal.raising_literal(r, op).items()} for r in rows]
        minor = block['raising_minor']
        coordinates = [(op, word(w)) for op, w in minor['keys']]
        selected = minor['pivot_columns']
        square = nmod_mat(len(coordinates), len(selected),
                          [raising[j].get(k, 0) % prime for k in coordinates for j in selected], prime)
        determinant = int(square.det()) if selected else 1
        assert determinant == minor['unit_minor_determinant'] and determinant
        checks['raising_minor_coordinates'] += len(coordinates) ** 2
        for coefficients in block['modular_kernel_recipes']:
            rebuilt = combine(rows, coefficients, prime)
            assert all(not {w: v % prime for w, v in literal.raising_literal(rebuilt, op).items() if v % prime}
                       for op in (1, 2, 3))
            modular_highest.append(rebuilt)
        exact = [combine(rows, coefficients) for coefficients in block['exact_lift_recipes']]
        assert exact == [row(v) for v in block['exact_rows']]
        assert all(not literal.raising_literal(r, op) for r in exact for op in (1, 2, 3))
        exact_highest.extend(exact)
    highest_stable = sum(characters.highest_dimension(8, tuple(receipt['weight']), 8).values())
    highest_finite = sum(characters.highest_dimension(3, tuple(receipt['weight']), 8).values())
    assert highest_stable - highest_finite == len(modular_highest) == len(exact_highest) == 20
    exact_words = sorted({w for r in exact_highest for w in r})
    assert fmpz_mat([[r.get(w, 0) for w in exact_words] for r in exact_highest]).rank() == 20
    images = [literal.q_literal(r) for r in modular_highest]
    assert all(not {w: v % prime for w, v in literal.q_literal(r).items() if v % prime} for r in images)
    minor = receipt['Q0_image_minor']
    coordinates = list(map(word, minor['keys']))
    selected = minor['pivot_columns']
    square = nmod_mat(len(coordinates), len(selected),
                      [images[j].get(w, 0) % prime for w in coordinates for j in selected], prime)
    determinant = int(square.det())
    assert determinant == minor['unit_minor_determinant'] == 1024
    outgoing_stable = sum(characters.highest_dimension(9, tuple(receipt['weight']), 9).values())
    outgoing_finite = sum(characters.highest_dimension(3, tuple(receipt['weight']), 9).values())
    assert outgoing_stable - outgoing_finite == len(selected) == 15
    exact_images = [literal.q_literal(r) for r in exact_highest]
    assert all(not literal.q_literal(r) for r in exact_images)
    checks.update(raw_rows=len(all_raw), exact_highest_rows=len(exact_highest),
                  modular_highest_rows=len(modular_highest),
                  exact_Q0_coefficients=sum(map(len, exact_images)), Q0_minor_coordinates=225)
    return {'path': str(path.relative_to(ROOT)), 'passed': True, 'checks': dict(checks),
            'raw_dimension': len(all_raw), 'highest_identity_dimension': 20,
            'Q0_rank': 15, 'outgoing_identity_dimension': 15, 'fortuitous_dimension': 0,
            'determinant': determinant, 'packet_sha256': receipt['packet_sha256'],
            'executed_producer_sha256': receipt['producer_sha256']}


def main(output):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    registration = load(HERE / 'IDENTITY_CONTROL_REGISTER.json')
    assert registration['controls'][0]['known_complete_highest_identity_dimension'] == 20
    result = [check(HERE / 'controls' / name) for name in ('small-full', 'small-leading')]
    sources = [Path(__file__), Path(literal.__file__), CHARACTER,
               Path(characters.characters.__file__), HERE / 'IDENTITY_CONTROL_REGISTER.json']
    receipt = {'passed': True, 'scope': 'Two registered existing Sp3 controls only; no new discovery or speed point',
               'independent_checks': result, 'source_sha256': {str(p.relative_to(ROOT)): sha(p) for p in sources},
               'wall_ns': time.monotonic_ns() - started, 'cpu_ns': time.process_time_ns() - cpu,
               'maximum_self_rss_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    Path(output).write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({'passed': True, 'controls': len(result), 'wall_ns': receipt['wall_ns'], 'cpu_ns': receipt['cpu_ns']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE / 'REVIEW_IDENTITY_CONTROLS.json')
    main(parser.parse_args().output)
