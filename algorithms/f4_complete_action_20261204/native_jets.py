"""Exact literal X/Y/Z words in the already published four-coordinate model.

X_i, Y_ij and Z_ijk have the definitions/signs of the public
global_source_jacobi.py.  In particular the archived Z equals minus the
three-odd-coordinate Taylor coefficient.  No colour-subspace map occurs.
Recipes are finite integer linear combinations of ordered words or traces.
An actual invariant basis is a separate, currently uncompleted obligation.
"""

from collections import Counter
from functools import cache
from itertools import combinations

LETTERS = tuple((i,) for i in range(4)) + tuple(combinations(range(4), 2)) + tuple(combinations(range(4), 3))


def parity(letter):
    return len(letter) == 2


def clean(expression):
    return {word: int(value) for word, value in expression.items() if value}


@cache
def q0_letter(letter):
    if len(letter) == 1:
        return ()
    if len(letter) == 2:
        i, j = letter
        return ((1, ((i,), (j,))), (-1, ((j,), (i,))))
    i, j, k = letter
    return ((1, ((i,), (j, k))), (-1, ((j, k), (i,))),
            (-1, ((j,), (i, k))), (1, ((i, k), (j,))),
            (1, ((k,), (i, j))), (-1, ((i, j), (k,))))


def q0_word(word):
    answer = Counter()
    preceding = 0
    for position, letter in enumerate(word):
        for coefficient, replacement in q0_letter(tuple(letter)):
            answer[word[:position] + replacement + word[position + 1:]] += (-1) ** preceding * coefficient
        preceding += parity(letter)
    return clean(answer)


def q0(expression):
    answer = Counter()
    for word, coefficient in expression.items():
        for target, value in q0_word(word).items():
            answer[target] += coefficient * value
    return clean(answer)


def canonical_trace(word):
    """Only graded cyclicity; no colour identities or assumed finite relations."""
    if not word:
        return (), 1
    total = sum(parity(letter) for letter in word)
    signs = {}
    prefix = 0
    for cut in range(len(word)):
        candidate = word[cut:] + word[:cut]
        phase = (-1) ** (prefix * (total - prefix))
        if candidate in signs and signs[candidate] != phase:
            return None, 0
        signs[candidate] = phase
        prefix += parity(word[cut])
    chosen = min(signs)
    return chosen, signs[chosen]


def canonical_product(traces):
    normalized = []
    phase = 1
    for word in traces:
        word, value = canonical_trace(tuple(word))
        if not value:
            return None, 0
        normalized.append(word)
        phase *= value
    odd = [sum(parity(letter) for letter in word) % 2 for word in normalized]
    for i, word in enumerate(normalized):
        for j in range(i + 1, len(normalized)):
            if word == normalized[j] and odd[i] and odd[j]:
                return None, 0
            if word > normalized[j] and odd[i] and odd[j]:
                phase = -phase
    return tuple(sorted(normalized)), phase


def q0_traces(expression):
    answer = Counter()
    for traces, coefficient in expression.items():
        preceding = 0
        for position, word in enumerate(traces):
            for target, value in q0_word(word).items():
                normalized, phase = canonical_product(traces[:position] + (target,) + traces[position + 1:])
                if phase:
                    answer[normalized] += coefficient * value * phase * (-1) ** preceding
            preceding += sum(parity(letter) for letter in word)
    return clean(answer)


def raising_word(word, lower):
    """The literal GL(4) action replacing lower+1 by lower, on every slot."""
    answer = Counter()
    for position, letter in enumerate(word):
        if lower + 1 not in letter:
            continue
        changed = tuple(lower if i == lower + 1 else i for i in letter)
        if len(set(changed)) != len(changed):
            continue
        inversions = sum(a > b for j, a in enumerate(changed) for b in changed[j + 1:])
        target = word[:position] + (tuple(sorted(changed)),) + word[position + 1:]
        answer[target] += (-1) ** inversions
    return clean(answer)


def raising(expression, lower):
    answer = Counter()
    for word, coefficient in expression.items():
        for target, value in raising_word(word, lower).items():
            answer[target] += coefficient * value
    return clean(answer)


def exterior_product(left, right):
    if left & right:
        return None, 0
    inversions = sum((right & ((1 << bit) - 1)).bit_count()
                     for bit in range(left.bit_length()) if left >> bit & 1)
    return left | right, (-1) ** inversions


def native_jet_content(traces):
    letters = [letter for word in traces for letter in word]
    return {"length": len(letters),
            "Taylor_weight": [sum(i in letter for letter in letters) for i in range(4)],
            "first_jets": sum(len(letter) == 1 for letter in letters),
            "second_jets": sum(len(letter) == 2 for letter in letters),
            "third_jets": sum(len(letter) == 3 for letter in letters)}
