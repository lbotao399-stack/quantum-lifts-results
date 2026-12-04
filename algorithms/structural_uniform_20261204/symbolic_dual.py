"""Exact native lower-adjoint identities over Q[N], with all S cores.

No interpolation and no stored task answer is used. Native polynomial
coefficients implement the original one-loop Fierz map with formal colour N.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import sys
import time


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'structural_reduction_20261204'))
from bootstrap import native
native()
from mixed_incoming import q, so_canon
from orthogonal_glueball_adjoint_replay import parents
from orthogonal_glueball_first_pair import PHI, GHOSTS
from orthogonal_glueball_second_pair import S, first_score, predecessors, tree_split, tree_columns
from rank_four_lowered_replay import Q1d_multi, terminal


@dataclass(frozen=True)
class Polynomial:
    coefficients: tuple

    def __init__(self, value=0):
        if isinstance(value, Polynomial):
            coeffs = value.coefficients
        elif isinstance(value, (list, tuple)):
            coeffs = tuple(Fraction(v) for v in value)
        else:
            coeffs = (Fraction(value),)
        while coeffs and not coeffs[-1]:
            coeffs = coeffs[:-1]
        object.__setattr__(self, 'coefficients', coeffs)

    def __bool__(self):
        return bool(self.coefficients)

    def __add__(self, other):
        other = Polynomial(other)
        return Polynomial(tuple((self.coefficients[i] if i < len(self.coefficients) else 0)
                                + (other.coefficients[i] if i < len(other.coefficients) else 0)
                                for i in range(max(len(self.coefficients), len(other.coefficients)))))

    __radd__ = __add__

    def __neg__(self):
        return Polynomial(tuple(-v for v in self.coefficients))

    def __sub__(self, other):
        return self + -Polynomial(other)

    def __rsub__(self, other):
        return Polynomial(other) + -self

    def __mul__(self, other):
        other = Polynomial(other)
        if not self or not other:
            return Polynomial()
        coefficients = [Fraction()] * (len(self.coefficients) + len(other.coefficients) - 1)
        for i, a in enumerate(self.coefficients):
            for j, b in enumerate(other.coefficients):
                coefficients[i + j] += a * b
        return Polynomial(coefficients)

    __rmul__ = __mul__

    def value(self, number):
        answer = Fraction()
        for c in self.coefficients[::-1]:
            answer = answer * number + c
        return answer

    def json(self):
        return [str(v) for v in self.coefficients]


def polynomial(value):
    return value if isinstance(value, Polynomial) else Polynomial(value)


def core_record(word, coefficient, grade):
    core = tuple(trace for trace in word if trace != S)
    plus = sum(letter[0] for trace in core for letter in trace)
    minus = sum(letter[1] for trace in core for letter in trace)
    assert plus == minus
    exponent_offset = grade + plus
    assert word.count(S) == 6 - exponent_offset
    return {'core': core, 'spectator_exponent': ['p', -exponent_offset],
            'coefficients_in_N': polynomial(coefficient).json()}


def main():
    started = time.monotonic()
    colour = Polynomial((0, 1))
    pure = (S,) * 6
    first_candidates = predecessors([pure])
    first = {word: polynomial(first_score(colour, word)) for word in first_candidates
             if first_score(colour, word)}
    assert all(len(c.coefficients) <= 2 for c in first.values())
    second_candidates = predecessors(first)
    second = {}
    for word in second_candidates:
        homotopy, section = tree_split(word)
        expected = Counter({word: 1})
        expected.subtract(section)
        assert q(homotopy) == {key: value for key, value in expected.items() if value}
        score = Polynomial()
        for parent, coefficient in homotopy.items():
            for raw, value in Q1d_multi(parent, colour, 'SO_odd').items():
                sign, target = so_canon(raw)
                if sign:
                    score -= sign * coefficient * polynomial(value) * first.get(target, Polynomial())
        if score:
            assert len(score.coefficients) <= 3
            second[word] = score
    print(json.dumps({'first_support': len(first), 'second_candidates': len(second_candidates),
                      'second_support': len(second)}), flush=True)
    counts, checks = [], []
    target_sign, target = terminal(pure)
    for order, current, lower in ((1, first, {pure: Polynomial(1)}),
                                   (2, second, first)):
        columns = sorted(tree_columns(current) | set(parents(lower, active_even=False)))
        maximum_offset = 0
        records = []
        for word in columns:
            classical = Polynomial()
            for term, coefficient in q({word: 1}).items():
                classical += coefficient * current.get(term, Polynomial())
            quantum = Polynomial()
            for raw, coefficient in Q1d_multi(word, colour, 'SO_odd').items():
                if order == 1:
                    sign, found = terminal(raw)
                    if sign and found == target:
                        quantum += target_sign * sign * polynomial(coefficient)
                else:
                    sign, found = so_canon(raw)
                    if sign:
                        quantum -= sign * polynomial(coefficient) * first.get(found, Polynomial())
            assert classical == quantum, (order, word, classical, quantum)
            record = core_record(word, classical, order)
            maximum_offset = max(maximum_offset, -record['spectator_exponent'][1])
            records.append(record)
        assert maximum_offset <= 4
        checks.append({'order': order, 'complete_column_count': len(columns),
                       'maximum_spectator_offset': maximum_offset,
                       'all_polynomial_residuals_zero': True,
                       'columns': records})
        counts.append(len(columns))
        print(json.dumps({'checked_order': order, 'columns': len(columns),
                          'maximum_spectator_offset': maximum_offset}), flush=True)
    result = {'status': 'passed', 'arithmetic': 'Exact Q[N], ascending coefficient lists; no interpolation.',
              'family': 'p>=6, N=p+5, original canonical S spectators',
              'first_adjoint': [core_record(word, value, 1) for word, value in sorted(first.items())],
              'second_adjoint': [core_record(word, value, 2) for word, value in sorted(second.items())],
              'first_candidate_count': len(first_candidates),
              'second_candidate_count': len(second_candidates),
              'first_maximum_colour_degree': max(len(c.coefficients)-1 for c in first.values()),
              'second_maximum_colour_degree': max(len(c.coefficients)-1 for c in second.values()),
              'complete_adjoint_identities': checks,
              'code_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
              'wall_seconds': time.monotonic()-started,
              'scope': 'Uniform uncorrected adjoints and every entering core; finite-relation descent and all-p positive source remain separate.'}
    path = HERE/'symbolic-dual.json'
    path.write_text(json.dumps(result, separators=(',', ':'))+'\n')
    print(json.dumps({'status': 'passed', 'output': str(path), 'counts': counts,
                      'wall_seconds': result['wall_seconds']}), flush=True)


if __name__ == '__main__':
    main()
