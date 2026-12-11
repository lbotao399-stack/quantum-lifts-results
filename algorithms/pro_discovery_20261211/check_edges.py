"""Compare independent edge matching with direct trace multiplication on exact words."""
import argparse
from collections import Counter
from hashlib import sha256
import itertools
import json
from pathlib import Path
from random import Random
import resource
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/su_full_jet_census_20261206"))
from low_levels import native
from trace_coefficients import backend as direct_backend, candidate
from edge_coefficients import coefficients


def run():
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    su = native(ROOT)
    from fortuity.full.wordenum import multitraces_with_content
    rng = Random(20261211)
    records = []
    profiles = [(2,), (3,), (2, 1), (2, 2), (3, 1), (3, 2), (2, 2, 1),
                (3, 3), (2, 2, 2), (4, 3), (3, 3, 2), (5, 5), (6, 6)]
    for counts in profiles:
        letters = [(j+1, 0, ()) for j in range(len(counts))]
        content = tuple(letter for letter, count in zip(letters, counts, strict=True) for _ in range(count))
        full = sorted(multitraces_with_content(content, len(content)))
        # Controls at length ten and twelve deliberately cover all formal words.
        words = [tuple(tuple(letters.index(letter) for letter in trace) for trace in word) for word in full]
        if not words:
            records.append(dict(multiplicities=counts, words=0, entries=0))
            continue
        shape = tuple((True, count) for count in counts)
        length = sum(counts)
        labels = np.asarray([j for j, count in enumerate(counts) for _ in range(count)], np.uint8)
        traces = np.asarray([[2*k + int(j+1 == len(trace)) for trace in word for j,k in enumerate(trace)]
                             for word in words], np.uint8)
        for colours in (3, 4, 5):
            points = set()
            for attempt in range(10000):
                monomial = candidate(rng.choice(words), colours, shape, rng)
                if monomial is not None:
                    points.add(monomial)
                if len(points) >= (12 if length >= 8 else 32):
                    break
            samples = sorted(points)
            _, direct = direct_backend()
            reference = np.empty((len(samples), len(words)), np.int64)
            if direct(colours, length, len(words), len(samples), labels, (1 << length)-1,
                      traces, np.asarray(samples, np.uint8), reference):
                raise ArithmeticError("The direct native trace evaluator refused a control")
            result = coefficients(colours, shape, words, samples)
            if not np.array_equal(reference, result):
                row, column = np.argwhere(reference != result)[0]
                raise ArithmeticError(dict(colours=colours, multiplicities=counts,
                    sample=samples[int(row)], word=words[int(column)],
                    direct=int(reference[row,column]), edge=int(result[row,column])))
            records.append(dict(colours=colours, multiplicities=counts, words=len(words),
                samples=len(samples), entries=int(result.size),
                nonzero_entries=int(np.count_nonzero(result)),
                integer_values_sha256=sha256(result.astype("<i8", copy=False).tobytes()).hexdigest()))
            print(json.dumps(records[-1]), flush=True)
    return dict(schema="native-pure-edge-independent-check-v1", passed=True,
                complete_profiles=profiles, comparisons=sum(row["entries"] for row in records),
                records=records, wall_ns=time.monotonic_ns()-wall, processor_ns=time.process_time_ns()-cpu,
                peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                sources={p.name:sha256(p.read_bytes()).hexdigest() for p in
                         (HERE/"edge_coefficients.py", HERE/"pure_trace_edges.cpp", HERE/"check_edges.py")},
                claim="Exact polynomial-coordinate controls; no cohomology search, new class, or scoring gate")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run()
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(result["comparisons"])
