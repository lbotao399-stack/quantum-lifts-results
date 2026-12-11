"""Independent structural inverse-parent inventory, with no quantum evaluation.

Only trace equivalence, graph reconnection and finite permutation actions
are implemented here. No production module, Q1 rule or source evaluator is
imported. The full native word conventions remain the published ones.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
import json


SCALARS = tuple((0, 0, (index,)) for index in range(3))
PLUS, MINUS = (1, 0, ()), (0, 1, ())
FIRST_JETS = (*SCALARS, PLUS, MINUS)
PERMUTATIONS = tuple(permutations(range(3)))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def word_from_json(value):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in value)


def compact_digest(value):
    result = sha256()
    encoder = json.JSONEncoder(separators=(',', ':'))
    for piece in encoder.iterencode(value):
        result.update(piece.encode())
    return result.hexdigest()


def fermion(letter):
    return int(len(letter[2]) % 2 == 0)


@lru_cache(maxsize=131072)
def canonical_trace(trace):
    """All signed dihedral presentations, rather than repeated word rotation."""
    if len(trace) < 2:
        return 0, ()
    odd_total = sum(map(fermion, trace))
    reversal = (-1) ** (len(trace) + odd_total * (odd_total - 1) // 2)
    least = None
    orientations = set()
    for ordered, base_sign in ((trace, 1), (trace[::-1], reversal)):
        prefix = 0
        for cut in range(len(ordered)):
            candidate = ordered[cut:] + ordered[:cut]
            sign = base_sign * (-1) ** (prefix * (odd_total - prefix))
            if least is None or candidate < least:
                least, orientations = candidate, {sign}
            elif candidate == least:
                orientations.add(sign)
            prefix += fermion(ordered[cut])
    if len(orientations) != 1:
        return 0, ()
    return orientations.pop(), least


def canonical_word(traces):
    sign = 1
    rows = []
    for trace in traces:
        orientation, normalized = canonical_trace(tuple(trace))
        if not orientation:
            return 0, ()
        sign *= orientation
        rows.append(normalized)
    odd = [trace for trace in rows if sum(map(fermion, trace)) % 2]
    if len(set(odd)) != len(odd):
        return 0, ()
    sign *= (-1) ** sum(left > right for i, left in enumerate(odd) for right in odd[i + 1:])
    return sign, tuple(sorted(rows))


def ordered_terminal(word):
    sign, factors = 1, []
    for trace in word:
        if len(trace) % 2:
            return 0, ()
        scalars, ghosts = [0, 0, 0], []
        for letter in trace:
            if letter in SCALARS:
                scalars[letter[2][0]] += 1
            elif letter == PLUS:
                ghosts.append(0)
            elif letter == MINUS:
                ghosts.append(1)
            else:
                raise ArithmeticError('The ordered target contains a non-first jet')
        if len(set(ghosts)) != len(ghosts):
            return 0, ()
        if ghosts == [1, 0]:
            sign = -sign
        factors.append((ghosts.count(0), ghosts.count(1), *scalars))
    key = lambda factor: (sum(factor), factor)
    odd = [key(factor) for factor in factors if (factor[0] + factor[1]) % 2]
    if len(set(odd)) != len(odd):
        return 0, ()
    sign *= (-1) ** sum(left > right for i, left in enumerate(odd) for right in odd[i + 1:])
    return sign, tuple(sorted(factors, key=key))


def multiset_orders(counts):
    keys = sorted(counts)
    total = sum(counts.values())
    path = []
    def visit():
        if len(path) == total:
            yield tuple(path)
            return
        for letter in keys:
            if counts[letter]:
                counts[letter] -= 1
                path.append(letter)
                yield from visit()
                path.pop()
                counts[letter] += 1
    yield from visit()


@lru_cache(None)
def trace_representatives(weight):
    letters = tuple(letter for letter, count in zip((PLUS, MINUS, *SCALARS), weight)
                    for _ in range(count))
    counts = Counter(letters)
    first = min(counts)
    counts[first] -= 1
    answer = set()
    # Every cyclic orbit has a presentation beginning with its least letter.
    for tail in multiset_orders(counts):
        sign, trace = canonical_trace((first, *tail))
        if sign:
            answer.add(trace)
    return tuple(sorted(answer))


def ordered_representatives(basis, coordinates):
    answer = {}
    for index in coordinates:
        for traces in product(*(trace_representatives(weight) for weight in basis[index])):
            sign, word = canonical_word(traces)
            if not sign:
                continue
            orientation, terminal = ordered_terminal(word)
            require(orientation and terminal == basis[index],
                    'An independently enumerated trace has the wrong ordered coordinate')
            require(word not in answer or answer[word] == index,
                    'Two ordered coordinates contain the same native trace representative')
            answer[word] = index
    return answer


@lru_cache(maxsize=4096)
def inverse_layouts(lengths, first, second):
    """Cut two graph edges and enumerate all three matchings of their ends."""
    size = sum(lengths)
    matching = [-1] * (2 * size)
    start = 0
    for length in lengths:
        for position in range(length):
            left = 2 * (start + position) + 1
            right = 2 * (start + (position + 1) % length)
            matching[left], matching[right] = right, left
        start += length
    edges = tuple((i, value) for i, value in enumerate(matching) if i < value)
    def edge_at(endpoint):
        return tuple(sorted((endpoint, matching[endpoint])))
    cuts = set()
    for left in (2 * first, 2 * first + 1):
        for right in (2 * second, 2 * second + 1):
            cuts.add(tuple(sorted((edge_at(left), edge_at(right)))))
        # Adjacent output marks can have their other cut edge on any trace,
        # including a spectator containing neither output mark.
        if matching[left] // 2 == second:
            for edge in edges:
                cuts.add(tuple(sorted((edge_at(left), edge))))
    layouts = set()
    for first_edge, second_edge in cuts:
        endpoints = sorted(set(first_edge + second_edge))
        if len(endpoints) == 2:
            choices = ((first_edge,),)
        else:
            require(len(endpoints) == 4, 'Two matching edges have an invalid intersection')
            a, b, c, d = endpoints
            choices = (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c)))
        for choice in choices:
            joined = matching.copy()
            for left, right in choice:
                joined[left], joined[right] = right, left
            unseen = set(range(size))
            cycles = []
            while unseen:
                beginning = 2 * min(unseen)
                endpoint = beginning
                cycle = []
                while True:
                    vertex = endpoint // 2
                    require(vertex in unseen, 'An inverse reconnection revisits a vertex')
                    unseen.remove(vertex)
                    cycle.append(vertex)
                    endpoint = joined[endpoint ^ 1]
                    if endpoint == beginning:
                        break
                cycles.append(tuple(cycle))
            if all(len(trace) > 1 for trace in cycles):
                layouts.add(tuple(cycles))
    return tuple(sorted(layouts))


def inverse_parents(targets, progress=None):
    answer = set()
    for number, word in enumerate(targets):
        letters = tuple(letter for trace in word for letter in trace)
        lengths = tuple(map(len, word))
        for first in (i for i, letter in enumerate(letters) if letter == PLUS):
            for second in (i for i, letter in enumerate(letters) if letter == MINUS):
                for layout in inverse_layouts(lengths, first, second):
                    for active, other in ((first, second), (second, first)):
                        for flavour in range(3):
                            changed = list(letters)
                            changed[active] = (0, 0, tuple(i for i in range(3) if i != flavour))
                            changed[other] = SCALARS[flavour]
                            sign, parent = canonical_word(tuple(tuple(changed[i] for i in trace)
                                                                for trace in layout))
                            if sign:
                                answer.add(parent)
        if progress is not None and number % 40 == 0:
            progress('independent parent inventory', completed=number + 1, parents=len(answer))
    return answer


@lru_cache(maxsize=131072)
def renamed_trace(trace, permutation, swap):
    sign, changed = 1, []
    for first, second, flavours in trace:
        names = tuple(permutation[i] for i in flavours)
        sign *= (-1) ** sum(left > right for i, left in enumerate(names) for right in names[i + 1:])
        changed.append((second, first, tuple(sorted(names))) if swap
                       else (first, second, tuple(sorted(names))))
    orientation, normalized = canonical_trace(tuple(changed))
    return sign * orientation, normalized


def renamed_word(word, permutation, swap):
    sign, traces = 1, []
    for trace in word:
        orientation, normalized = renamed_trace(trace, permutation, swap)
        if not orientation:
            return 0, ()
        sign *= orientation
        traces.append(normalized)
    # Individual traces are already normalized; only their exterior ordering
    # remains, so a second dihedral enumeration is unnecessary.
    odd = [trace for trace in traces if sum(map(fermion, trace)) % 2]
    if len(set(odd)) != len(odd):
        return 0, ()
    sign *= (-1) ** sum(left > right for i, left in enumerate(odd) for right in odd[i + 1:])
    return sign, tuple(sorted(traces))


def inverse_permutation(permutation):
    return tuple(permutation.index(i) for i in range(3))


def fill_orbit_cache(word, cache, eligible):
    presentations = defaultdict(list)
    phases = defaultdict(set)
    for permutation in PERMUTATIONS:
        character = (-1) ** sum(a > b for i, a in enumerate(permutation) for b in permutation[i + 1:])
        for swap in (0, 1):
            orientation, image = renamed_word(word, permutation, swap)
            require(orientation, 'An invertible renaming annihilated a nonzero native word')
            presentations[image].append((permutation, swap))
            phases[image].add(orientation * character * (-1) ** swap)
    if any(len(values) != 1 for values in phases.values()):
        for image in presentations:
            if image in eligible:
                cache[image] = None
        return
    representative = min(presentations)
    maps_to_representative = presentations[representative]
    for image, maps_to_image in presentations.items():
        if image not in eligible:
            continue
        first, first_swap = maps_to_image[0]
        inverse = inverse_permutation(first)
        possibilities = [(tuple(permutation[inverse[i]] for i in range(3)), swap ^ first_swap)
                         for permutation, swap in maps_to_representative]
        chosen, swap = min(possibilities)
        cache[image] = representative, inverse_permutation(chosen), swap


def group_parents(incoming, progress=None):
    eligible = set()
    odd_active = 0
    for parent in incoming:
        letters = [letter for trace in parent for letter in trace]
        active = [(trace, letter) for trace in parent for letter in trace
                  if letter[0] + letter[1] + len(letter[2]) == 2]
        require(len(letters) == 24 and len(active) == 1,
                'An inverse parent does not have the complete one-second-jet domain')
        require(all(letter in FIRST_JETS or letter == active[0][1] for letter in letters)
                and active[0][1][:2] == (0, 0) and len(active[0][1][2]) == 2,
                'An inverse parent has an unallowed active input')
        charge = [sum(letter[i] for letter in letters) for i in (0, 1)]
        charge += [sum(i in letter[2] for letter in letters) for i in range(3)]
        require(charge == [5, 5, 5, 5, 5], 'An inverse parent has an incorrect native weight')
        if len(active[0][0]) % 2:
            odd_active += 1
        else:
            eligible.add(parent)
    cache, groups = {}, defaultdict(list)
    forced_zero = 0
    for number, parent in enumerate(sorted(eligible)):
        if parent not in cache:
            fill_orbit_cache(parent, cache, eligible)
        data = cache[parent]
        if data is None:
            forced_zero += 1
        else:
            representative, inverse, swap = data
            groups[representative].append((inverse, swap))
        if progress is not None and number % 10000 == 0:
            progress('independent source-character orbits', completed=number + 1,
                     orbits=len(groups), negative_stabilizers=forced_zero)
    retained = sum(map(len, groups.values()))
    require(retained + forced_zero + odd_active == len(incoming),
            'The complete inverse-parent partition does not close')
    return groups, dict(complete_inverse_parent_count=len(incoming),
        odd_active_trace_zero_parents=odd_active,
        negative_stabilizer_parents=forced_zero,
        retained_parent_transform_count=retained,
        quantum_action_orbit_count=len(groups))


def reconstruct_inventory(basis, coordinates, progress=None):
    targets = ordered_representatives(basis, coordinates)
    if progress is not None:
        progress('independent ordered representatives', count=len(targets))
    incoming = inverse_parents(targets, progress)
    raw_hash = compact_digest(sorted(incoming))
    groups, counts = group_parents(incoming, progress)
    counts.update(ordered_representative_count=len(targets),
                  complete_inverse_parent_sha256=raw_hash,
                  complete_parent_transform_sha256=compact_digest(sorted(groups.items())))
    return groups, counts
