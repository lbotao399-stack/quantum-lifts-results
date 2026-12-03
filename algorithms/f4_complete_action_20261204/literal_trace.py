"""Literal full26 F4 trace networks with independent first/second/third jets.

All arithmetic is exact modulo the requested prime.  This is a recipe
evaluator, not a complete-basis claim.  It never imports the historical
colour-selection code.  Independent third-jet values and the two exterior
second-jet components are retained, including in native predecessor values.
"""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import gzip
import json
import random

import numpy as np

from native_jets import exterior_product, parity, q0_letter

HERE = Path(__file__).resolve().parent
COMMIT = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
RELATIVE = "algorithms/dual_singlets_20261118/f4/j36_source/global_boundaries/representation26.json.gz"
HEIGHTS = (4, 4, 3, 3)
OFFSETS = (0, 4, 8, 11)
PAIRS = tuple(combinations(range(4), 2))
TRIPLES = tuple(combinations(range(4), 3))


@lru_cache(None)
def native_representation():
    path = HERE / "inputs" / COMMIT / RELATIVE
    manifest = json.loads((HERE.parent / "f4_complete_source_20261124/survival_input_manifest.json").read_text())
    records = manifest if isinstance(manifest, list) else manifest.get("files", manifest.get("inputs"))
    record = next(row for row in records if row["commit"] == COMMIT and row["path"] == RELATIVE)
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != record["sha256"]:
        raise ValueError("native full26 representation digest mismatch")
    raw = json.loads(gzip.decompress(path.read_bytes()))
    matrices = np.zeros((52, 26, 26), dtype=np.int64)
    for k, entries in enumerate(raw["matrices"]):
        for i, j, value in entries:
            if int(value) != value:
                raise ArithmeticError("nonintegral native generator")
            matrices[k, i, j] = value
    return matrices, digest


def add(left, right, prime, scale=1):
    result = {key: value.copy() for key, value in left.items()}
    for key, value in right.items():
        result[key] = (result.get(key, 0) + (scale % prime) * value) % prime
    return {key: value for key, value in result.items() if np.any(value)}


def multiply(left, right, prime):
    # Every factor has entries in0..p-1 and the contracted colour dimension
    # is26.  Reducing after each product proves signed-int64 arithmetic exact.
    if 26 * (prime - 1) ** 2 >= 2**63:
        raise OverflowError("matrix product exceeds the certified int64 bound")
    result = {}
    for a, first in left.items():
        for b, second in right.items():
            mask, phase = exterior_product(a, b)
            if phase:
                value = (first @ second) % prime
                result[mask] = (result.get(mask, 0) + phase * value) % prime
    return {key: value for key, value in result.items() if np.any(value)}


def scalar_product(left, right, prime):
    result = Counter()
    for a, first in left.items():
        for b, second in right.items():
            mask, phase = exterior_product(a, b)
            if phase:
                result[mask] = (result[mask] + phase * int(first) * int(second)) % prime
    return {key: value for key, value in result.items() if value}


def trace(values, prime):
    return {mask: int(np.trace(value) % prime) for mask, value in values.items()
            if int(np.trace(value) % prime)}


def assignment(seed, prime, with_derivation=True):
    generators, digest = native_representation()
    rng = random.Random(seed)
    coefficients = np.asarray([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)], dtype=np.int64)
    raw = (coefficients @ generators.reshape(52, -1)).reshape(20, 26, 26) % prime
    jets = {(i,): {0: raw[i]} for i in range(4)}
    jets.update({pair: {1: raw[4 + 2 * k], 2: raw[5 + 2 * k]} for k, pair in enumerate(PAIRS)})
    jets.update({triple: {3: raw[16 + k]} for k, triple in enumerate(TRIPLES)})

    def commutator(first, second):
        return add(multiply(first, second, prime), multiply(second, first, prime), prime, -1)

    if with_derivation:
        for pair in PAIRS:
            i, j = pair
            jets[pair][4] = commutator(jets[i,], jets[j,])[0]
        # Build the third-jet action from the original second jets only.
        # Multiplying the derivation parameter on the left gives a minus
        # sign when it passes either retained odd evaluation parameter.
        for i, j, k in TRIPLES:
            x = {0: raw[i]}
            y = {0: raw[j]}
            z = {0: raw[k]}
            yz = {mask: value for mask, value in jets[j, k].items() if mask in (1, 2)}
            xz = {mask: value for mask, value in jets[i, k].items() if mask in (1, 2)}
            xy = {mask: value for mask, value in jets[i, j].items() if mask in (1, 2)}
            value = add(add(commutator(x, yz), commutator(y, xz), prime, -1), commutator(z, xy), prime)
            for mask, coefficient in value.items():
                target, phase = exterior_product(4, mask)
                jets[i, j, k][target] = phase * coefficient % prime
    return jets, {"seed": seed, "prime": prime,
                  "native_representation_sha256": digest,
                  "independent_native_coefficient_sha256": sha256(coefficients.astype("<i8").tobytes()).hexdigest(),
                  "independent_first_jets": 4, "independent_second_jet_directions": 12,
                  "independent_third_jets": 4, "derivation_parameter": with_derivation}


def slot_group(slot):
    if not 0 <= slot < 14:
        raise ValueError("Taylor slot outside the declared14-slot block")
    return next(group for group, start in reversed(tuple(enumerate(OFFSETS))) if slot >= start)


def validate_recipe(traces):
    slots = [slot for word in traces for token in word for slot in token]
    if sorted(slots) != list(range(14)) or any(not 1 <= len(token) <= 3 for word in traces for token in word):
        raise ValueError("recipe must retain exactly the14 distinct native Taylor slots")
    # Relative to the fixed epsilon slots, rather than to an accidentally
    # reordered derivative word.  This matters when both derivative inputs
    # belong to the same epsilon column.
    phase = (-1) ** sum(first > second and slot_group(first) == slot_group(second)
                        for i, first in enumerate(slots) for second in slots[i + 1:])
    groups = tuple(tuple(tuple(slot_group(slot) for slot in token) for token in word) for word in traces)
    return groups, phase


@lru_cache(maxsize=32768)
def extensions(token, mask):
    choices = [[label for label in range(HEIGHTS[group]) if mask >> (OFFSETS[group] + label) & 1] for group in token]
    values = []
    for labels in product(*choices):
        if len(set(labels)) != len(labels):
            continue
        previous = mask
        inversions = sum(first > second for i, first in enumerate(labels) for second in labels[i + 1:])
        for group, label in reversed(tuple(zip(token, labels))):
            previous ^= 1 << (OFFSETS[group] + label)
            local = (previous >> OFFSETS[group]) & ((1 << HEIGHTS[group]) - 1)
            inversions += (local >> (label + 1)).bit_count()
        values.append((previous, (-1) ** inversions, tuple(sorted(labels))))
    return tuple(values)


@lru_cache(maxsize=4096)
def splits(mask, counts):
    available = [[i for i in range(HEIGHTS[group]) if mask >> (OFFSETS[group] + i) & 1] for group in range(4)]
    result = []
    for chosen in product(*(combinations(labels, count) for labels, count in zip(available, counts))):
        first = sum(1 << (OFFSETS[group] + label) for group, labels in enumerate(chosen) for label in labels)
        inversions = sum(a > b for labels, selected in zip(available, chosen) for a in selected for b in labels if b not in selected)
        result.append((first, mask ^ first, (-1) ** inversions))
    return tuple(result)


class LiteralTrace:
    def __init__(self, seed, prime, with_derivation=True):
        self.prime = prime
        self.jets, self.input_receipt = assignment(seed, prime, with_derivation)
        self.identity = {0: np.eye(26, dtype=np.int64)}

        @lru_cache(maxsize=4096)
        def word(tokens, mask):
            if not tokens:
                if mask:
                    raise ValueError("unused Taylor slots")
                return self.identity
            result = {}
            for previous, phase, letter in extensions(tokens[-1], mask):
                result = add(result, multiply(word(tokens[:-1], previous), self.jets[letter], prime), prime, phase)
            return result

        self.word = word

    def _traces(self, groups, mask):
        if not groups:
            return {0: 1} if not mask else {}
        if len(groups) == 1:
            return trace(self.word(groups[0], mask), self.prime)
        counts = tuple(sum(token.count(group) for token in groups[0]) for group in range(4))
        result = Counter()
        for first, rest, phase in splits(mask, counts):
            left = trace(self.word(groups[0], first), self.prime)
            right = self._traces(groups[1:], rest)
            for target, value in scalar_product(left, right, self.prime).items():
                result[target] = (result[target] + phase * value) % self.prime
        return {mask: value for mask, value in result.items() if value}

    def evaluate(self, traces):
        groups, phase = validate_recipe(traces)
        return {mask: phase * value % self.prime for mask, value in self._traces(groups, (1 << 14) - 1).items()}

    def source_and_action(self, traces):
        length = sum(len(word) for word in traces)
        values = self.evaluate(traces)
        if length == 12:
            return {"source": values.get(3, 0), "Q0": -values.get(5, 0) % self.prime}
        if length == 13:
            return {"source": values.get(1, 0), "Q0": values.get(4, 0)}
        if length == 14:
            return {"source": values.get(0, 0), "Q0": 0}
        raise ValueError("outside the declared adjacent cochain lengths")

    def clear(self):
        self.word.cache_clear()


def derivative(traces):
    result = []
    preceding = 0
    for t, word in enumerate(traces):
        local = preceding
        for position, token in enumerate(word):
            for coefficient, replacement in q0_letter(tuple(token)):
                target = traces[:t] + (word[:position] + replacement + word[position + 1:],) + traces[t + 1:]
                result.append((coefficient * (-1) ** local, target))
            local += parity(token)
        preceding = local
    return result


def pilot_recipes(seed, count=16):
    """Fixed finite candidate profile; completeness is never inferred here."""
    rng = random.Random(seed)
    answer = []
    for content in ("one_third", "two_second", "one_second", "first_only"):
        for index in range(count):
            slots = list(range(14))
            rng.shuffle(slots)
            sizes = {"one_third": (3,), "two_second": (2, 2), "one_second": (2,), "first_only": ()}[content]
            tokens = []
            position = 0
            for size in sizes:
                tokens.append(tuple(slots[position:position + size]))
                position += size
            tokens.extend((slot,) for slot in slots[position:])
            rng.shuffle(tokens)
            # Both a connected full trace and two independently closed traces
            # occur; this choice does not import any historical candidate.
            if index % 2:
                cut = 3 + index % (len(tokens) - 5)
                traces = (tuple(tokens[:cut]), tuple(tokens[cut:]))
            else:
                traces = (tuple(tokens),)
            validate_recipe(traces)
            answer.append({"jet_content": content, "index": index, "traces": traces})
    return answer
