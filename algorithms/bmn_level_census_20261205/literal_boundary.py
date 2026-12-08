"""Collect integral trace variations by exterior degree without retaining expanded source rows."""
from array import array
from collections import Counter
from functools import lru_cache

import numpy as np
from scipy.sparse import csr_matrix

from shared_trace_evaluation import evaluate_prepared, sparse_blocks
from trace_derivations import expand


@lru_cache(maxsize=65536)
def encoded_trace(trace):
    return bytes(i+1 for i in trace) + bytes(1)


class TraceCoefficients:
    def __init__(self, rows):
        self.words = {}
        self.indices = array("i")
        self.values = bytearray()
        self.offsets = np.zeros(rows+1, dtype=np.int64)

    def add(self, word, value):
        col = self.words.setdefault(word, len(self.words))
        residue = value % 251
        if residue:
            self.indices.append(col)
            self.values.append(residue)

    def blocks(self):
        words = sorted(self.words)
        # The delimiter zero precedes all seven letter codes. Byte order is
        # therefore exactly the tuple ordering of the native multitraces.
        order = np.fromiter((self.words[w] for w in words), dtype=np.int32, count=len(words))
        where = np.empty_like(order)
        where[order] = np.arange(len(order), dtype=np.int32)
        matrix = csr_matrix((np.frombuffer(self.values,dtype=np.uint8),
                             where[np.frombuffer(self.indices,dtype=np.intc)],
                             self.offsets), shape=(len(self.offsets)-1,len(words)))
        return words, sparse_blocks(matrix.tocsc())


def evaluate_boundary(weight, spin, packet, classes, libraries):
    from fortuity.bmn.words import charges_of_content, content
    from paired_sources import expression

    count = len(packet["witnesses"])
    remaining = Counter(s["degree"] for s in packet["probes"])
    by_degree = {d:TraceCoefficients(count) for d in remaining}
    roots = ((0,1),(1,0),(1,2),(2,1)) if len(set(weight)) == 1 else ((0,1),(1,2))
    charge = (spin,*weight)

    @lru_cache(maxsize=32768)
    def source_charge(word):
        return charges_of_content(content(word))

    for row, (layout, assignment) in enumerate(packet["witnesses"]):
        source = expression(weight, tuple(map(tuple,layout)), assignment)
        if not source or any(source_charge(w) != charge for w in source):
            raise ArithmeticError("The integral source is zero or has the wrong charge")
        if any(expand(source, indices) for indices in roots):
            raise ArithmeticError("The integral source fails a flavour root equation")
        for word, coeff in expand(source).items():
            encoded = b"".join(map(encoded_trace, word))
            degree = encoded.count(4) + encoded.count(5) + encoded.count(6)
            if degree in by_degree:
                by_degree[degree].add(encoded, coeff)
        for coefficients in by_degree.values():
            coefficients.offsets[row+1] = len(coefficients.indices)
    source_charge.cache_clear()

    def prepare(degree):
        remaining[degree] -= 1
        coefficients = by_degree[degree] if remaining[degree] else by_degree.pop(degree)
        return coefficients.blocks()

    return evaluate_prepared(packet["group"], 251, packet["width"], count, packet["probes"],
                             classes, libraries, prepare, True, packed=True)
