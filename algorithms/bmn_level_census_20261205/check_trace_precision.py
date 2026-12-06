"""Compare both prime-251 evaluators with the symbolically expanded trace differential."""
import argparse
from copy import copy
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from compressed_images import compiled, make_frame, setup
from review_compressed import literal_trace_evaluator


def check(repository, libraries):
    classes = setup(repository)
    from fortuity.bmn.words import Q_multi, canon_multi, content

    rng = np.random.default_rng(20261206)
    report = []
    for group in ("G2", "Sp3"):
        count = 0
        digest = sha256()
        for degree in range(10):
            frame = make_frame(classes, group, degree, 1, degree+1, 497+degree, 251)
            for extreme in (False, True):
                fields = copy(frame)
                if extreme:
                    fields.L = {letter:(parity, np.where(a % 2, 250, 249).astype(np.int64))
                                for letter,(parity,a) in frame.L.items()}
                wide = compiled(libraries, group, 251, fields, degree, narrow=False)
                narrow = compiled(libraries, group, 251, fields, degree, narrow=True)
                literal_wide = literal_trace_evaluator(fields, group, libraries, narrow=False)
                literal_narrow = literal_trace_evaluator(fields, group, libraries, narrow=True)
                for has_strength in (False, True):
                    odd = degree-1 if has_strength else degree+1
                    if odd < 0:
                        continue
                    source = list(map(int, rng.integers(0,3,size=3)))
                    source.extend(map(int, rng.integers(3,6,size=odd)))
                    if has_strength:
                        source.append(6)
                    words = []
                    for i in range(8):
                        sequence = tuple(map(int, rng.permutation(source)))
                        mid = len(sequence)//2
                        words.append((sequence[:mid], sequence[mid:]) if mid >= 2 and i % 2 else (sequence,))
                    values = wide(words)
                    reduced = narrow(words)
                    if values.dtype != np.int64 or reduced.dtype != np.int64 or not np.array_equal(values, reduced):
                        raise ArithmeticError(("The two native derivatives differ", group, degree))
                    for word, row in zip(words, values, strict=True):
                        sign, canonical = canon_multi(word)
                        images = Q_multi(canonical) if sign else {}
                        terms = [(w,c*sign) for w,c in images.items() if sum(content(w)[3:6]) == degree]
                        expected = np.zeros(fields.ncols, dtype=np.int64)
                        if terms:
                            traces, coefficients = zip(*terms)
                            literal = literal_wide(traces)
                            if not np.array_equal(literal, literal_narrow(traces)):
                                raise ArithmeticError(("The literal trace values differ", group, degree))
                            if word == words[0]:
                                independent = fields.eval_words([traces[0]], dtype=np.int64)
                                if not np.array_equal(independent[0] % 251, literal[0]):
                                    raise ArithmeticError(("The NumPy trace contraction differs", group, degree))
                            expected = np.asarray(coefficients, dtype=np.int64) @ literal
                        if not np.array_equal(expected % 251, row):
                            raise ArithmeticError(("The symbolically expanded derivative differs", group, degree))
                    count += values.size
                    digest.update(values.astype("<u2").tobytes())
        report.append(dict(group=group, independently_checked_coordinates=count, sha256=digest.hexdigest()))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("--libraries", required=True, type=Path)
    a = p.parse_args()
    print(json.dumps(check(a.repository.resolve(), a.libraries.resolve()), indent=2))
