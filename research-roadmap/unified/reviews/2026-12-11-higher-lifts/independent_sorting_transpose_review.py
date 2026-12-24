"""Independent multiset enumeration of the complete published finite controls.

The producer control and its permutation generator are never imported. This
review shares the unchanged native canonicalization, forward homotopy and Q0.
The proposed inverse is imported only as the implementation being tested.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[4]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'algorithms/higher_lifts_20261211'))
from sorting_transpose import transpose
from mixed_incoming import so_canon, q
from orthogonal_glueball_second_pair import tree_split


def freeze(value):
    return tuple(map(freeze, value)) if isinstance(value, list) else value


def arrangements(letters):
    counts = Counter(letters)
    ordered = sorted(counts)
    current = []
    def visit():
        if len(current) == len(letters):
            yield tuple(current)
            return
        for letter in ordered:
            if counts[letter]:
                counts[letter] -= 1
                current.append(letter)
                yield from visit()
                current.pop()
                counts[letter] += 1
    yield from visit()


def catalog(contents):
    options = []
    for content in contents:
        words = set()
        for literal in arrangements(content):
            sign, canonical = so_canon((literal,))
            if sign:
                words.add(canonical[0])
        options.append(sorted(words))
    words = set()
    current = []
    def visit(index):
        if index == len(options):
            sign, canonical = so_canon(tuple(current))
            if sign:
                words.add(canonical)
            return
        for trace in options[index]:
            current.append(trace)
            visit(index + 1)
            current.pop()
    visit(0)
    return words


def decode(rows):
    result = {freeze(word): Fraction(coefficient) for word, coefficient in rows}
    assert len(result) == len(rows) and all(result.values())
    return result


def run():
    resource.setrlimit(resource.RLIMIT_AS, (1024**3, 1024**3))
    resource.setrlimit(resource.RLIMIT_CPU, (120, 120))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    receipt = HERE / 'sorting-transpose-control.json'
    old = json.loads(receipt.read_text())
    assert old['passed'] and old['source_snapshot_before'] == old['source_snapshot_after']
    for name, digest in old['source_snapshot_before'].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    totals = Counter()
    cases = []
    for case in old['cases']:
        sources = catalog(freeze(case['complete_trace_contents']))
        assert sources == set(map(freeze, case['complete_native_source_catalog']))
        expected = defaultdict(dict)
        for source in sources:
            homotopy, section = tree_split(source)
            boundary = defaultdict(Fraction, {source: Fraction(1)})
            for word, coefficient in section.items():
                boundary[word] -= coefficient
            assert q(homotopy) == {word: coefficient for word, coefficient in boundary.items() if coefficient}
            for parent, coefficient in homotopy.items():
                assert coefficient
                expected[parent][source] = coefficient
        recorded = {freeze(row['parent']): decode(row['complete_transpose'])
                    for row in case['complete_forward_and_transpose_rows']}
        assert len(recorded) == len(case['complete_forward_and_transpose_rows'])
        assert dict(expected) == recorded
        for parent, coefficients in expected.items():
            assert transpose(parent) == coefficients
        assert len(sources) == case['complete_source_count']
        assert len(expected) == case['complete_parent_count']
        count = sum(map(len, expected.values()))
        totals.update(sources=len(sources), parents=len(expected), entries=count)
        cases.append({'name': case['name'], 'sources': len(sources),
                      'parents': len(expected), 'entries': count})
    assert dict(totals) == {'sources': 39, 'parents': 70, 'entries': 181}
    counterexample = old['counterexample']
    source, parent = freeze(counterexample['source']), freeze(counterexample['parent'])
    assert so_canon(source) == (1, source) and so_canon(parent) == (1, parent)
    assert source not in set(map(freeze, counterexample['old_inverse_candidates']))
    homotopy, section = tree_split(source)
    assert homotopy[parent] == -1
    assert homotopy == decode(counterexample['full_literal_tree_split'])
    assert section == decode(counterexample['full_literal_ordered_section'])
    assert transpose(parent) == decode(counterexample['corrected_complete_transpose'])
    assert tuple(sum((letter[axis] if axis < 2 else letter[2].count(axis - 2))
                     for trace in source for letter in trace) for axis in range(5)) == (6, 6, 4, 4, 4)
    for name, digest in old['source_snapshot_before'].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    result = {'schema': 'independent-sorting-transpose-control-review-v1',
              'passed': True, 'reviewer': '/root',
              'control_sha256': sha256(receipt.read_bytes()).hexdigest(),
              'reviewer_source_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
              'cases': cases, 'complete_totals': dict(totals),
              'exact_counterexample_coefficient': '-1',
              'producer_control_imported': False,
              'shared_primitives': ['native canonicalization', 'unchanged forward tree_split', 'native classical q'],
              'general_completeness_established_by_finite_tests': False,
              'structural_proof_review': 'The active comparison-event inverse and all earlier sorted spectator words exhaust every possible nonzero forward term; final forward evaluation supplies its full coefficient.',
              'higher_page_decision': False, 'score_claim': 0,
              'processor_nanoseconds': time.process_time_ns() - cpu,
              'elapsed_nanoseconds': time.monotonic_ns() - wall,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    output = HERE / 'sorting-transpose-independent-review.json'
    with output.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps(result))


if __name__ == '__main__':
    run()
