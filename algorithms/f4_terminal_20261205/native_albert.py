"""Exact modular full-cubic tensors and reverse native differentiation.

No irreducible colour projector or colour-subspace selection is constructed.
Double arrays hold exact integers; every dot product is proved below 2**53.
"""
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import gzip
import json
import random
import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'f4_native_checkpoint_20261204'
NATIVE = HERE.parent / 'f4_resume_20261204/native26.json.gz'
NATIVE_SHA = '49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0'
CUBIC_SHA = '03ad3705cc69c129c53b4c6b2e43891e910b2c619a7f6a9bf24070b821937221'
PAIRS = tuple(combinations(range(4), 2))
PERMS = tuple(permutations(range(3)))


def sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


def reduce(value, prime):
    # Inputs are integral binary64 numbers and abs(value) < 2**53.
    return value - prime * np.floor(value / prime)


def axis_apply(value, matrix, axis, prime):
    moved = np.moveaxis(value, axis, 0)
    shape = moved.shape
    answer = reduce(matrix @ moved.reshape(26, -1), prime).reshape(shape)
    return np.moveaxis(answer, 0, axis)


class Tape:
    def __init__(self, base, matrices, prime):
        self.values = [base]
        self.rules = [None]
        self.matrices = matrices
        self.prime = prime

    def apply(self, parent, matrix, axis):
        result = axis_apply(self.values[parent], self.matrices[matrix], axis, self.prime)
        self.values.append(result)
        self.rules.append(('apply', parent, matrix, axis))
        return len(self.values) - 1

    def add(self, terms):
        value = np.zeros_like(self.values[0])
        for coefficient, index in terms:
            value += coefficient * self.values[index]
        self.values.append(reduce(value, self.prime))
        self.rules.append(('sum', terms))
        return len(self.values) - 1

    def backward(self, last, seed):
        gradients = {last: seed}
        matrix_gradients = np.zeros((len(self.matrices), 26, 26), dtype=np.float64)
        p = self.prime
        def accumulate(index, gradient):
            if index:
                gradients[index] = reduce(gradients[index] + gradient, p) if index in gradients else gradient
        for index in range(last, 0, -1):
            gradient = gradients.pop(index, None)
            rule = self.rules[index]
            if gradient is not None:
                if rule[0] == 'sum':
                    for coefficient, parent in rule[1]:
                        accumulate(parent, reduce(coefficient * gradient, p))
                else:
                    _, parent, matrix, axis = rule
                    front = np.moveaxis(gradient, axis, 0).reshape(26, -1)
                    before = np.moveaxis(self.values[parent], axis, 0).reshape(26, -1)
                    matrix_gradients[matrix] = reduce(matrix_gradients[matrix] + front @ before.T, p)
                    if parent:
                        accumulate(parent, axis_apply(gradient, self.matrices[matrix].T, axis, p))
            self.values[index] = None
        return matrix_gradients


def half_tape(base, first, commutators, pattern, prime, transpose=False):
    matrices = list(first) + list(commutators)
    if transpose:
        matrices = [matrix.T for matrix in matrices]
    tape = Tape(base, matrices, prime)
    end_terms = []
    a, b, c = pattern['end']
    for pair_index, (i, j) in enumerate(PAIRS):
        k, l = [x for x in range(4) if x not in (i, j)]
        begin = tape.apply(0, 4 + pair_index, a)
        for k0, l0 in ((k, l), (l, k)):
            node = tape.apply(begin, k0, b)
            node = tape.apply(node, l0, c)
            end_terms.append((sign((i, j, k0, l0)), node))
    end = tape.add(end_terms)
    middle_terms = []
    for order in PERMS:
        node = end
        for axis, label in zip(pattern['middle'], order):
            node = tape.apply(node, label, axis)
        middle_terms.append((sign(order), node))
    result = tape.add(middle_terms)
    return tape, result


class NativeAlbert:
    def __init__(self, seed, prime=1009):
        self.seed, self.prime = int(seed), int(prime)
        if prime not in (1009, 1013):
            raise ValueError('unregistered modulus')
        # Largest reduction-free dot product is a full26^4 scalar contraction.
        self.integer_bound = 26**4 * (prime - 1)**2
        assert self.integer_bound < 2**53
        assert sha256(NATIVE.read_bytes()).hexdigest() == NATIVE_SHA
        cubic_path = OLD / 'albert_bank/cubic.json'
        assert sha256(cubic_path.read_bytes()).hexdigest() == CUBIC_SHA
        native = json.loads(gzip.decompress(NATIVE.read_bytes()))
        cubic = json.loads(cubic_path.read_text())
        self.generators = np.zeros((52, 26, 26), dtype=np.float64)
        for a, entries in enumerate(native['matrices']):
            for i, j, value in entries:
                self.generators[a, i, j] = int(value)
        rng = random.Random(seed)
        self.coefficients = np.asarray([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)], dtype=np.int64)
        self.first = reduce((self.coefficients[:4] @ self.generators.reshape(52, -1)).reshape(4, 26, 26), prime)
        self.commutators = [reduce(self.first[i] @ self.first[j] - self.first[j] @ self.first[i], prime) for i, j in PAIRS]
        metric = np.zeros((26, 26), dtype=np.int64)
        for i, j, value in native['form']:
            metric[i, j] = int(value)
        # Independent exact modular Gauss elimination of the full native metric.
        augmented = [[int(metric[i, j]) % prime for j in range(26)] + [int(i == j) for j in range(26)] for i in range(26)]
        for column in range(26):
            pivot = next(k for k in range(column, 26) if augmented[k][column])
            augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
            scale = pow(augmented[column][column], -1, prime)
            augmented[column] = [a * scale % prime for a in augmented[column]]
            for k in range(26):
                if k != column:
                    value = augmented[k][column]
                    augmented[k] = [(a - value*b) % prime for a,b in zip(augmented[k], augmented[column])]
        self.inverse_metric = np.array([row[26:] for row in augmented], dtype=np.float64)
        assert np.array_equal(reduce(metric @ self.inverse_metric, prime), np.eye(26))
        raw_cubic = np.zeros((26,26,26),dtype=np.float64)
        for i,j,k,value in cubic['cubic']:
            raw_cubic[i,j,k]=int(value) % prime
        self.cubic = raw_cubic
        flat = raw_cubic.reshape(26**2,26)
        self.lower = reduce(reduce(flat @ self.inverse_metric, prime) @ flat.T, prime).reshape((26,)*4)
        self.upper = self.lower
        for axis in range(4):
            self.upper = axis_apply(self.upper, self.inverse_metric, axis, prime)

    def evaluate(self, candidate, halves, gradient=True):
        p = self.prime
        left, il = half_tape(self.lower, self.first, self.commutators, halves[candidate['left_half']], p, True)
        right, ir = half_tape(self.upper, self.first, self.commutators, halves[candidate['right_half']], p, False)
        join = candidate['join']
        lv, rv = left.values[il], right.values[ir]
        right_joined = rv.transpose(join)
        scalar = int(np.sum(lv * right_joined)) % p
        if not gradient:
            return scalar
        gl = left.backward(il, right_joined)
        gr = right.backward(ir, lv.transpose(np.argsort(join)))
        # Undo left transpose only after differentiating the formed commutator.
        gl = gl.transpose(0,2,1)
        matrix_gradient = reduce(gl[:4] + gr[:4], p)
        for pair_index,(i,j) in enumerate(PAIRS):
            opened = reduce(gl[4+pair_index] + gr[4+pair_index], p)
            matrix_gradient[i] = reduce(matrix_gradient[i] + opened @ self.first[j].T - self.first[j].T @ opened, p)
            matrix_gradient[j] = reduce(matrix_gradient[j] + self.first[i].T @ opened - opened @ self.first[i].T, p)
        colours = reduce(matrix_gradient.reshape(4,676) @ self.generators.reshape(52,676).T, p).astype(np.int64)
        preimage_colours = reduce(gl[4:].reshape(6,676) @ self.generators.reshape(52,676).T,p).astype(np.int64)
        # Exact one-second-jet source: all312 coefficients, no colour omissions.
        image = sum(int(np.sum(gl[4+k]*self.commutators[k])) for k in range(6)) % p
        assert image == scalar
        return {'scalar':scalar,'gradient':colours,'middle_preimage':preimage_colours,
                'Q0_preimage_check':image, 'maximum_dot_product_bound':self.integer_bound}
