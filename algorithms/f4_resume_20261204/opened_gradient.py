"""All 312 native coefficients of a literal one-second-jet F4 cochain.

The odd letter is opened once as a 26-by-26 matrix.  Cyclic differentiation
then obtains every native colour coefficient from six matrix contractions.
No colour slice, polynomial interpolation, or assumed relation is used.
"""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import random
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE.parent / "f4_complete_action_20261204"
sys.path.insert(0, str(UPSTREAM))
import literal_trace

COMMIT = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
RELATIVE = "algorithms/dual_singlets_20261118/f4/j36_source/global_boundaries/representation26.json.gz"
NATIVE_SHA256 = "49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0"
PAIRS = tuple(combinations(range(4), 2))
FULL_MASK = (1 << 14) - 1


@lru_cache(None)
def native_representation():
    """Read one explicitly pinned public blob; no unlisted input is read."""
    path = HERE / "native26.json.gz"
    if not path.is_file():
        raise FileNotFoundError("Run materialize_native() before the bounded trial")
    raw = path.read_bytes()
    if len(raw) != 1406 or sha256(raw).hexdigest() != NATIVE_SHA256:
        raise ValueError("native full26 representation differs from its public pin")
    obj = json.loads(gzip.decompress(raw))
    matrices = np.zeros((52, 26, 26), dtype=np.int64)
    for colour, entries in enumerate(obj["matrices"]):
        for i, j, value in entries:
            if int(value) != value:
                raise ArithmeticError("nonintegral native generator")
            matrices[colour, i, j] = int(value)
    return matrices, NATIVE_SHA256


def materialize_native(repository):
    path = HERE / "native26.json.gz"
    if path.is_file() and sha256(path.read_bytes()).hexdigest() == NATIVE_SHA256:
        return
    raw = subprocess.check_output(["git", "show", COMMIT + ":" + RELATIVE], cwd=repository)
    if len(raw) != 1406 or sha256(raw).hexdigest() != NATIVE_SHA256:
        raise ValueError("the requested public blob failed authentication")
    path.write_bytes(raw)


# Only replace the scalar reference's input loader. Its scalar contractions,
# Taylor alternations and exterior signs remain the published implementation.
literal_trace.native_representation = native_representation


def marked_last(traces):
    """Cyclically cut after the unique odd second jet; keep its actual slots."""
    traces = tuple(tuple(tuple(token) for token in word) for word in traces)
    marked = [(t, i) for t, word in enumerate(traces)
              for i, token in enumerate(word) if len(token) == 2]
    if len(marked) != 1 or any(len(token) != 1 for t, word in enumerate(traces)
                             for i, token in enumerate(word) if (t, i) != marked[0]):
        raise ValueError("exactly one second jet and twelve first jets are required")
    t, i = marked[0]
    word = traces[t]
    rotated = word[i + 1:] + word[:i + 1]
    result = (rotated,) + traces[:t] + traces[t + 1:]
    literal_trace.validate_recipe(result)
    return result


class OpenedGradient:
    def __init__(self, seed, prime):
        if prime not in (1009, 1013):
            raise ValueError("this bounded control supports only its two registered primes")
        self.prime, self.seed = int(prime), int(seed)
        self.generators, self.native_sha256 = native_representation()
        if 26 * (prime - 1) ** 2 >= 2**63:
            raise OverflowError("matrix multiplication exceeds the exact int64 bound")
        # This is the identical first-jet assignment used by the scalar oracle.
        rng = random.Random(seed)
        self.coefficients = np.asarray([[rng.randrange(-3, 4) for _ in range(52)]
                                        for _ in range(20)], dtype=np.int64)
        raw = (self.coefficients @ self.generators.reshape(52, -1)).reshape(20, 26, 26) % prime
        self.first = tuple(raw[i] for i in range(4))
        self.identity = np.eye(26, dtype=np.int64)

        @lru_cache(maxsize=32768)
        def word(tokens, mask):
            if not tokens:
                if mask:
                    raise ValueError("unused Taylor slots")
                return self.identity
            value = np.zeros((26, 26), dtype=np.int64)
            for previous, phase, labels in literal_trace.extensions(tokens[-1], mask):
                if len(labels) != 1:
                    raise ValueError("only even first jets occur in the opened word cache")
                value = (value + phase * ((word(tokens[:-1], previous) @ self.first[labels[0]]) % prime)) % prime
            return value

        @lru_cache(maxsize=32768)
        def even_traces(groups, mask):
            if not groups:
                return int(mask == 0)
            if len(groups) == 1:
                return int(np.trace(word(groups[0], mask)) % prime)
            counts = tuple(sum(token.count(group) for token in groups[0]) for group in range(4))
            value = 0
            for first_mask, rest_mask, phase in literal_trace.splits(mask, counts):
                value = (value + phase * int(np.trace(word(groups[0], first_mask)))
                         * even_traces(groups[1:], rest_mask)) % prime
            return value

        self.word, self.even_traces = word, even_traces

    def evaluate(self, traces):
        groups, global_phase = literal_trace.validate_recipe(marked_last(traces))
        marked, spectators = groups[0], groups[1:]
        counts = tuple(sum(token.count(group) for token in marked) for group in range(4))
        matrices = np.zeros((6, 26, 26), dtype=np.int64)
        splits = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
        for marked_mask, rest_mask, split_phase in splits:
            scalar = self.even_traces(spectators, rest_mask)
            if not scalar:
                continue
            for previous, phase, pair in literal_trace.extensions(marked[-1], marked_mask):
                index = PAIRS.index(pair)
                factor = global_phase * split_phase * phase * scalar % self.prime
                matrices[index] = (matrices[index] + factor * self.word(marked[:-1], previous)) % self.prime
        # Each contraction is trace(T_a M_ij), in the unchanged native basis.
        bound = 676 * int(np.max(np.abs(self.generators))) * (self.prime - 1)
        if bound >= 2**63:
            raise OverflowError("native-colour contraction exceeds the exact int64 bound")
        coordinates = np.einsum("aij,kji->ka", self.generators, matrices, optimize=False) % self.prime
        source = sum(int(coordinates[k] @ self.coefficients[4 + 2 * k]) for k in range(6)) % self.prime
        action = 0
        for k, (i, j) in enumerate(PAIRS):
            commutator = (self.first[i] @ self.first[j] - self.first[j] @ self.first[i]) % self.prime
            action = (action + int(np.sum(commutator * matrices[k].T))) % self.prime
        return {"coordinates": coordinates.astype(int).tolist(), "source": source, "Q0": action,
                "native_coordinate_count": 312, "word_cache": self.word.cache_info()._asdict(),
                "even_trace_cache": self.even_traces.cache_info()._asdict()}

    def clear(self):
        self.word.cache_clear()
        self.even_traces.cache_clear()


def scalar_coordinate(seed, prime, traces, coordinate):
    """Original scalar evaluator with precisely one native odd coordinate on."""
    generators, _ = native_representation()
    evaluator = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
    for pair in PAIRS:
        evaluator.jets[pair] = {}
    pair_index, colour = divmod(coordinate, 52)
    evaluator.jets[PAIRS[pair_index]] = {1: generators[colour] % prime}
    result = evaluator.evaluate(tuple(tuple(tuple(token) for token in word) for word in traces)).get(1, 0)
    evaluator.clear()
    return int(result)
