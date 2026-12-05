"""Uniform adjoint substitutions through two letters above the Pfaffian.

The stream makes exact identities, not a completeness claim. Character
saturation remains mandatory in the caller. Optional trace-count projection
is only a set of coordinates of the specified full identity recipes.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations

import identity_source as source
native = source.native
diagrams = source.diagrams


@lru_cache(maxsize=4096)
def pfaffian_projection(pair_word, minimum_traces):
    if minimum_traces <= 0:
        return diagrams.pfaffian_relation(pair_word)
    letters = tuple(letter for trace in pair_word for letter in trace)
    parities = tuple(int(native.is_ferm(letter)) for letter in letters)
    result = Counter()
    for cycles, coefficient in diagrams.contraction_diagrams(len(pair_word)):
        if len(cycles) < minimum_traces:
            continue
        order = tuple(index for cycle in cycles for index in cycle)
        coefficient *= (-1) ** sum(a > b and parities[a] and parities[b]
            for i, a in enumerate(order) for b in order[i + 1:])
        word = tuple(tuple(letters[index] for index in cycle) for cycle in cycles)
        sign, canonical = native.canonical(word)
        if sign:
            result[canonical] += coefficient * sign
    return tuple((word, value) for word, value in result.items() if value)


def multiply_trace(row, trace):
    result = Counter()
    for word, value in row.items():
        sign, canonical = native.canonical(word + (trace,))
        if sign:
            result[canonical] += value * sign
    return {word: value for word, value in result.items() if value}


def _decode_letter(value):
    return int(value[0]), int(value[1]), tuple(value[2])


def _commutator(left, right):
    return (((left, right), 1), ((right, left),
        -(-1) ** (int(native.is_ferm(left)) * int(native.is_ferm(right)))))


def _cubic(ordered):
    reversal = (-1) ** sum(native.is_ferm(a) and native.is_ferm(b)
        for i, a in enumerate(ordered) for b in ordered[i + 1:])
    result = Counter({ordered: 1})
    result[ordered[::-1]] += reversal
    return tuple((word, value) for word, value in result.items() if value)


def _fresh(content, parity, index=0):
    order = max((letter[0] for letter in content), default=0) + 1 + index
    return order, 0, () if parity else (0,)


def reconstruct(rank, recipe, minimum_traces=0):
    kind = recipe['kind']
    if kind in ('minimal-pfaffian', 'commutator-pfaffian'):
        pair_word = native.decoded(recipe['pair_word'])
        if len(pair_word) != rank + 1 or any(len(trace) != 2 for trace in pair_word):
            raise ValueError('Recipe has incorrect Pfaffian order')
        row = dict(pfaffian_projection(pair_word, minimum_traces))
        if kind == 'commutator-pfaffian':
            placeholder = _decode_letter(recipe['placeholder'])
            left, right = _decode_letter(recipe['left']), _decode_letter(recipe['right'])
            row = source.substitute(row, placeholder, _commutator(left, right))
        return row
    if kind not in ('trace-product-pfaffian', 'cubic-pfaffian', 'double-commutator-pfaffian'):
        row = source.reconstruct_recipe(rank, recipe)
        return {word: value for word, value in row.items() if len(word) >= minimum_traces}
    pair_word = native.decoded(recipe['pair_word'])
    if len(pair_word) != rank + 1 or any(len(trace) != 2 for trace in pair_word):
        raise ValueError('Decorated recipe has incorrect Pfaffian order')
    cutoff = max(0, minimum_traces - int(kind == 'trace-product-pfaffian'))
    row = dict(pfaffian_projection(pair_word, cutoff))
    if kind == 'trace-product-pfaffian':
        return multiply_trace(row, tuple(_decode_letter(letter) for letter in recipe['trace']))
    if kind == 'cubic-pfaffian':
        placeholder = _decode_letter(recipe['placeholder'])
        ordered = tuple(_decode_letter(letter) for letter in recipe['ordered'])
        if native.is_ferm(placeholder) != (sum(native.is_ferm(letter) for letter in ordered) % 2):
            raise ValueError('Cubic placeholder has incorrect parity')
        return source.substitute(row, placeholder, _cubic(ordered))
    for entry in recipe['substitutions']:
        placeholder = _decode_letter(entry['placeholder'])
        left, right = _decode_letter(entry['left']), _decode_letter(entry['right'])
        if native.is_ferm(placeholder) != ((native.is_ferm(left) + native.is_ferm(right)) % 2):
            raise ValueError('Commutator placeholder has incorrect parity')
        row = source.substitute(row, placeholder, _commutator(left, right))
    return row


def relations(rank, content, leading=False, minimum_traces=None):
    cutoff = (rank + 1 if leading else 0) if minimum_traces is None else minimum_traces
    if len(content) <= 2 * rank + 3:
        if cutoff:
            for _, recipe in source.structured_relations(rank, content, leading=True):
                yield reconstruct(rank, recipe, cutoff), recipe
        else:
            yield from source.structured_relations(rank, content, False)
        return
    if len(content) != 2 * rank + 4:
        return
    pairs = sorted(set(combinations(content, 2)))
    for pair in pairs:
        sign, canonical_pair = native.canonical((pair,))
        if not sign:
            continue
        remaining = list(content)
        for letter in pair:
            remaining.remove(letter)
        for pair_word in sorted(diagrams.pair_words(tuple(remaining))):
            recipe = {'kind': 'trace-product-pfaffian',
                      'pair_word': native.encoded(pair_word), 'trace': canonical_pair[0]}
            yield reconstruct(rank, recipe, cutoff), recipe
    for triple in sorted(set(combinations(content, 3))):
        remaining = list(content)
        for letter in triple:
            remaining.remove(letter)
        placeholder = _fresh(content, sum(native.is_ferm(letter) for letter in triple) % 2)
        pair_words = sorted(diagrams.pair_words(tuple(sorted(remaining + [placeholder]))))
        for ordered in sorted(set(permutations(triple))):
            if ordered > ordered[::-1] or not _cubic(ordered):
                continue
            for pair_word in pair_words:
                recipe = {'kind': 'cubic-pfaffian', 'pair_word': native.encoded(pair_word),
                          'placeholder': placeholder, 'ordered': ordered}
                yield reconstruct(rank, recipe, cutoff), recipe
    for first in pairs:
        if first[0] == first[1] and not native.is_ferm(first[0]):
            continue
        remaining = list(content)
        for letter in first:
            remaining.remove(letter)
        for second in sorted(set(combinations(remaining, 2))):
            if second < first or (second[0] == second[1] and not native.is_ferm(second[0])):
                continue
            rest = list(remaining)
            for letter in second:
                rest.remove(letter)
            placeholders = [_fresh(content, sum(native.is_ferm(letter) for letter in pair) % 2, index)
                            for index, pair in enumerate((first, second))]
            for pair_word in sorted(diagrams.pair_words(tuple(sorted(rest + placeholders)))):
                recipe = {'kind': 'double-commutator-pfaffian',
                          'pair_word': native.encoded(pair_word),
                          'substitutions': [{'placeholder': placeholder, 'left': pair[0], 'right': pair[1]}
                              for placeholder, pair in zip(placeholders, (first, second))]}
                yield reconstruct(rank, recipe, cutoff), recipe


def clear_caches():
    pfaffian_projection.cache_clear()
    diagrams.pfaffian_relation.cache_clear()
