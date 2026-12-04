"""Lossless streamed native-polynomial loading with shared immutable words."""
from fractions import Fraction
import gzip
from pathlib import Path

import ijson


class WordInterner:
    def __init__(self):
        self.letters, self.traces, self.words = {}, {}, {}

    def word(self, encoded):
        traces = []
        for trace in encoded:
            letters = []
            for a, b, theta in trace:
                letter = (a, b, tuple(theta))
                letters.append(self.letters.setdefault(letter, letter))
            trace = tuple(letters)
            traces.append(self.traces.setdefault(trace, trace))
        word = tuple(traces)
        return self.words.setdefault(word, word)

    def row(self, encoded):
        result = {}
        for coefficient, word in encoded:
            word = self.word(word)
            assert word not in result, "Duplicate encoded trace monomial"
            result[word] = Fraction(coefficient)
        return result


def read_rows(path, prefix, selected=None, interner=None):
    path = Path(path)
    interner = interner or WordInterner()
    selected = set(selected) if selected is not None else None
    result = []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as source:
        for index, encoded in enumerate(ijson.items(source, prefix)):
            if selected is None or index in selected:
                result.append(interner.row(encoded))
    if selected is not None:
        assert len(result) == len(selected)
    return result


def load_formal_packet(workdir):
    path = Path(workdir) / "formal_complex.json.gz"
    interner = WordInterner()
    formal = {length: read_rows(path, f"bases.{length}.item", interner=interner)
              for length in (10, 11, 12)}
    incoming = read_rows(path, "incoming.item", interner=interner)
    outgoing = read_rows(path, "outgoing.item", interner=interner)
    return formal, incoming, outgoing
