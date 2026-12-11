"""Compare a literal full native row with its complete flavour reconstruction.

The direct row is a development normalization control, not a timing receipt.
Only rows explicitly completed on every ordered coordinate are compared.
"""
from fractions import Fraction
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import time


def run(frame_path, direct_path, out):
    cpu = time.process_time()
    frame = json.loads(gzip.decompress(frame_path.read_bytes()))
    direct = json.loads(gzip.decompress(direct_path.read_bytes()))
    assert frame['status'] == 'complete_exact_flavour_frame'
    assert frame['full_basis'] == direct['basis']
    dimension = frame['complete_dimension']
    controls = []
    for row in direct['rows']:
        if not row.get('complete', False):
            continue
        assert len(row['coefficients']) == dimension
        expected = list(map(Fraction, row['coefficients']))
        reconstructed = [Fraction()] * dimension
        for block in frame['blocks']:
            for coordinate, column in zip(block['free_coordinates'], block['kernel']):
                for index, coefficient in column:
                    reconstructed[index] += expected[coordinate] * Fraction(coefficient)
        nonzero_residuals = sum(a != b for a, b in zip(expected, reconstructed))
        assert not nonzero_residuals
        controls.append({'native_row': row['index'],
                         'complete_coordinate_count': dimension,
                         'nonzero_residuals': nonzero_residuals,
                         'coefficient_sha256': row['coefficient_sha256']})
    assert controls, 'No complete direct row is available.'
    record = {'status': 'passed_complete_native_row_control',
              'frame_sha256': sha256(frame_path.read_bytes()).hexdigest(),
              'direct_packet_sha256': sha256(direct_path.read_bytes()).hexdigest(),
              'controls': controls,
              'direct_packet_scope': 'Development control. The native constructor received tuple-normalization and domain-guard edits during the direct run; neither changes these original tuple-valued row inputs. This is not a frozen performance measurement.',
              'cpu_seconds': time.process_time() - cpu,
              'verifier_sha256': sha256(Path(__file__).read_bytes()).hexdigest()}
    out.write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--direct', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.frame, args.direct, args.out)
