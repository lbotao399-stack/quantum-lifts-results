#!/usr/bin/env python3
"""Exhaustive small-word check of the new natural homotopy, not a panel run."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
import time

from so11 import setup


def validate():
    import mixed_incoming as traces
    from full_hw_so import raise_word
    from orthogonal_glueball_first_pair import PHI, GHOSTS
    from so11_algebra import natural_primitive, natural_leading_terms
    words = set()
    for length in (3, 5):
        for letters in product(PHI + GHOSTS, repeat=length):
            for split in (None, 2) if length == 5 else (None,):
                raw = (letters,) if split is None else (letters[:split], letters[split:])
                sign, word = traces.so_canon(raw)
                if sign:
                    words.add(word)
    counts = Counter()
    for word in sorted(words):
        primitive = natural_primitive(word)
        assert traces.q(primitive) == {word: 1}
        for parent, coefficient in primitive.items():
            assert natural_leading_terms(parent).get(word, 0) == coefficient
            counts['inverse_entries'] += 1
        for root in (1, 2, 3):
            left, right = Counter(), Counter()
            for target, c in raise_word(word, root).items():
                for term, a in natural_primitive(target).items():
                    left[term] += c * a
            for target, c in primitive.items():
                for term, a in raise_word(target, root).items():
                    right[term] += c * a
            assert {v: c for v, c in left.items() if c} == {v: c for v, c in right.items() if c}
            counts['raising_checks'] += 1
        counts['source_words'] += 1
    return {'status': 'passed', 'scope': 'all canonical first-jet words of lengths 3, 5 and trace split 2+3',
            **counts}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    setup(args.sources)
    start = time.monotonic()
    result = validate()
    result['seconds'] = time.monotonic() - start
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result))
