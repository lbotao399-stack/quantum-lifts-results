"""Complete native symmetry equations, solved without applying an idempotent.

Raw invariant contractions span the full rotation highest weight, with both
charge-conjugation eigenvalues.  The negative eigenspace is then the exact
kernel of the literal charge-conjugation-plus-identity equations.
"""
from collections import Counter
from math import factorial, gcd, lcm
from random import Random

from flint import fmpq_mat

from characters import character_pair


def profiles(total, length, minimum=1):
    if length == 1:
        if total >= minimum:
            yield (total,)
        return
    for value in range(minimum, total // length + 1):
        for rest in profiles(total-value, length-1, value):
            yield (value, *rest)


def raw_contraction(su, degrees, second_degree, random):
    """One integral invariant contraction; no conjugation condition imposed."""
    slots = [j for j, degree in enumerate(degrees) for _ in range(degree)]
    random.shuffle(slots)
    pairs = list(zip(slots[:2*second_degree:2], slots[1:2*second_degree:2], strict=True))
    if any(left == right for left, right in pairs):
        return {}
    length = len(degrees)
    permutation = list(range(length))
    random.shuffle(permutation)
    if any(j == value for j, value in enumerate(permutation)):
        return {}
    traces, unseen = [], set(range(length))
    while unseen:
        trace, j = [], min(unseen)
        while j in unseen:
            unseen.remove(j)
            trace.append(j)
            j = permutation[j]
        traces.append(trace)
    result = Counter()
    for mask in range(1 << second_degree):
        lower = [0] * length
        for j, pair in enumerate(pairs):
            lower[pair[(mask >> j) & 1]] += 1
        letters = [(degree-j, j, ()) for degree, j in zip(degrees, lower, strict=True)]
        coefficient = (-1) ** mask.bit_count()
        for first, second, _ in letters:
            coefficient *= factorial(first) * factorial(second)
        sign, word = su.canonical_multi(tuple(tuple(letters[j] for j in trace) for trace in traces))
        if sign:
            result[word] += sign * coefficient
    return {word: value for word, value in result.items() if value}


def add_column(expression, echelon, prime=1000003):
    column = {key: int(value) % prime for key, value in expression.items() if int(value) % prime}
    while column:
        pivot = min(column)
        factor = column[pivot]
        if pivot not in echelon:
            inverse = pow(factor, -1, prime)
            echelon[pivot] = {key: value*inverse % prime for key, value in column.items()}
            return pivot
        for key, value in echelon[pivot].items():
            reduced = (column.get(key, 0)-factor*value) % prime
            if reduced:
                column[key] = reduced
            else:
                column.pop(key, None)
    return None


def raising(su, expression):
    result = Counter()
    for word, coefficient in expression.items():
        for t, trace in enumerate(word):
            for j, (first, second, theta) in enumerate(trace):
                if second:
                    changed = trace[:j]+((first+1, second-1, theta),)+trace[j+1:]
                    sign, destination = su.canonical_multi(word[:t]+(changed,)+word[t+1:])
                    if sign:
                        result[destination] += sign*(first+1)*coefficient
    return {word: value for word, value in result.items() if value}


def complete_kernel(repository, su, shape, length, maximum_trials=250000):
    negative, positive = character_pair(repository, 0, shape, length)
    expected = negative+positive
    if not expected:
        return [], dict(full_dimension=0, negative_dimension=0, positive_dimension=0,
                        generator_trials=[], equation_pivots=[], free_columns=[])
    degrees = list(profiles(sum(shape), length))
    if not degrees:
        raise ArithmeticError("A nonempty native character has no derivative profiles")
    random = Random(2026121100+length)
    echelon, basis, trials = {}, [], []
    for trial in range(maximum_trials):
        raw = raw_contraction(su, degrees[trial % len(degrees)], shape[1], random)
        if not raw:
            continue
        # The second vector is another complete native cochain.  Neither vector
        # is replaced by an eigenspace average or an eigenspace difference.
        for reversed_order, expression in enumerate((raw, su.conjugate(raw))):
            if add_column(expression, echelon) is None:
                continue
            if raising(su, expression):
                raise ArithmeticError("An invariant contraction violates its literal raising equation")
            basis.append(expression)
            trials.append([trial, reversed_order])
            if len(basis) == expected:
                break
        if len(basis) == expected:
            break
    if len(basis) != expected:
        raise RuntimeError(f"The full native highest weight was not saturated: {len(basis)} of {expected}")
    equations = []
    for expression in basis:
        column = Counter(expression)
        column.update(su.conjugate(expression))
        equations.append({word: value for word, value in column.items() if value})
    independent, pivot_rows, echelon = [], [], {}
    for j, equation in enumerate(equations):
        pivot = add_column(equation, echelon)
        if pivot is not None:
            independent.append(j)
            pivot_rows.append(pivot)
    if len(independent) != positive:
        raise ArithmeticError("The full conjugation equations disagree with the complete character")
    free = sorted(set(range(expected))-set(independent))
    matrix = fmpq_mat([[equations[j].get(word, 0) for j in independent] for word in pivot_rows])
    right = fmpq_mat([[equations[j].get(word, 0) for j in free] for word in pivot_rows])
    solved = matrix.solve(right) if positive else fmpq_mat(0, len(free))
    kernel = []
    for column, free_column in enumerate(free):
        denominator = lcm(*(int(solved[row, column].denominator) for row in range(positive)))
        result = Counter({word: denominator*value for word, value in basis[free_column].items()})
        for row, selected in enumerate(independent):
            coefficient = int(-denominator*solved[row, column])
            if coefficient:
                for word, value in basis[selected].items():
                    result[word] += coefficient*value
        result = {word: value for word, value in result.items() if value}
        divisor = gcd(*result.values())
        result = {word: value//divisor for word, value in result.items()}
        if raising(su, result) or su.conjugate(result) != {word: -value for word, value in result.items()}:
            raise ArithmeticError("The exact complete-kernel residual is nonzero")
        kernel.append(result)
    if len(kernel) != negative:
        raise ArithmeticError("The complete negative conjugation kernel has the wrong dimension")
    return kernel, dict(full_dimension=expected, negative_dimension=negative,
                       positive_dimension=positive, generator_trials=trials,
                       equation_pivots=independent, free_columns=free,
                       construction="Full literal conjugation-plus-identity kernel; every native trace residual verified")
