#!/usr/bin/env python3
"""Fresh literal checks of the factorized exterior matrices; no reconstruction import."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from opened_hessian import scalar_coordinate


def main(output):
    resource.setrlimit(resource.RLIMIT_CPU, (120, 125))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3,) * 2)
    started = time.process_time_ns()
    path = HERE / 'results/receipt.json'
    receipt = json.loads(path.read_text())
    coordinates = [(1, 87), (28, 207), (102, 311), (152, 47), (210, 36), (305, 181)]
    checks = []
    for case in receipt['cases']:
        raw = gzip.decompress((HERE / 'results' / case['file']).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == case['matrix_residue_sha256']
        matrix = np.frombuffer(raw, dtype='<u2').reshape(312, 312)
        traces = tuple(tuple(tuple(letter) for letter in trace) for trace in case['traces'])
        for row, column in coordinates:
            value = scalar_coordinate(case['first_jet_seed'], case['prime'], traces, row, column)
            assert value == int(matrix[row, column]), (case['case'], row, column)
            checks.append({'case': case['case'], 'row': row, 'column': column, 'value': value})
    result = {'schema': 'independent-separated-odd-traces-literal-controls-v1', 'passed': True,
              'receipt_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
              'checker_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'original_scalar_helper_sha256': hashlib.sha256((HERE.parent / 'opened_hessian.py').read_bytes()).hexdigest(),
              'checks': checks, 'compared_entries': len(checks),
              'nonzero_checks': sum(c['value'] != 0 for c in checks),
              'cpu_ns': time.process_time_ns() - started,
              'peak_rss_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
              'scope': 'Fresh original literal scalar evaluation; no factorized or batched reconstruction call. This is not a second complete native reconstruction.'}
    if output:
        output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ['passed', 'compared_entries', 'nonzero_checks', 'cpu_ns', 'peak_rss_bytes']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    main(parser.parse_args().out)
