"""Execute the complete independent SO19 structural review before final arithmetic.

No producer module, source coefficient or native quantum coefficient is used.
This is the same full inverse-incidence and signed-orbit reconstruction needed
by verify_first_image.py, saved with its complete data and authenticated inputs.
"""
import argparse
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import resource
import time

from first_image_inventory import compact_digest, reconstruct_inventory, require

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DATA = ROOT / 'algorithms/higher_lifts_20261211'
JOINT_HASH = '17b9a7cd028e900f1f474e0912063f441cb14ded8549479dcdfca94cebe2c620'
REVIEW_HASH = 'f5914e09c7a4f47458c5cb06c78a28489cb9d57bd5279201dbbb902408d901e4'
CHECKER_HASH = '84ad8c96220ecc7f809acad562cf71a4d3fc34d066a5287023535cad7e7411cc'
INVENTORY_HASH = 'a9d2364450a10dfdcc9f4f34106995afb6d3e492b7e4e23e67db36ccc8aa21af'
PARENT_HASH = '1dd529cbc06625a03eb411e7426ef8aa7e26ac85f15b93f3601b967986239ecc'
TRANSFORM_HASH = '54557ae67e5d1aa19cfc3a4dc4a4c12404f88dccf6e0badacdd20b1b3c59ede0'


def digest(path):
    result = sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def run(out, receipt):
    require(not out.exists() and not receipt.exists(), 'Preserve earlier inventory executions')
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    paths = [Path(__file__).resolve(), HERE / 'first_image_inventory.py',
             HERE / 'verify_joint_frame.py', HERE / 'joint-frame-review.json',
             DATA / 'so19-joint-frame.json.gz']
    before = {str(path.relative_to(ROOT)): digest(path) for path in paths}
    require(digest(paths[-1]) == JOINT_HASH and digest(paths[-2]) == REVIEW_HASH
            and digest(paths[-3]) == CHECKER_HASH and digest(paths[1]) == INVENTORY_HASH,
            'The accepted complete frame or structural source changed')
    review = json.loads(paths[-2].read_text())
    require(review['passed'] and review['joint_packet_sha256'] == JOINT_HASH
            and review['complete_ordered_coordinates'] == 59169
            and review['joint_kernel_dimension'] == 152,
            'The accepted complete frame theorem is missing')
    frame = json.loads(gzip.decompress(paths[-1].read_bytes()))
    basis = tuple(tuple(map(tuple, word)) for word in frame['full_basis'])
    coordinates = frame['frame_coordinates']
    require(len(basis) == len(set(basis)) == 59169
            and len(coordinates) == len(set(coordinates)) == 152,
            'The entire ordered universe and joint frame are required')

    def progress(stage, **values):
        print(json.dumps({'stage': stage, **values,
            'processor_nanoseconds': time.process_time_ns() - cpu}), flush=True)

    groups, coverage = reconstruct_inventory(basis, coordinates, progress)
    require(coverage['ordered_representative_count'] == 805
            and coverage['complete_inverse_parent_count'] == 268443
            and coverage['complete_inverse_parent_sha256'] == PARENT_HASH
            and coverage['odd_active_trace_zero_parents'] == 0
            and coverage['negative_stabilizer_parents'] == 9
            and coverage['quantum_action_orbit_count'] == 109393
            and coverage['complete_parent_transform_sha256'] == TRANSFORM_HASH,
            'The complete independent inventory differs from the original production inventory')
    ordered = sorted(groups.items())
    require(compact_digest(ordered) == TRANSFORM_HASH, 'The saved complete transformation order differs')
    after = {str(path.relative_to(ROOT)): digest(path) for path in paths}
    require(before == after, 'An independent inventory source or frame changed')
    packet = {'schema': 'independently-executed-complete-so19-inventory-v1',
        'status': 'complete_independent_structural_inventory',
        'source_parameters': {'N': 19, 'p': 10, 'r': 5},
        'joint_frame_sha256': JOINT_HASH, 'joint_frame_review_sha256': REVIEW_HASH,
        'source_snapshot_before': before, 'source_snapshot_after': after,
        'coverage': coverage, 'coordinates': coordinates, 'groups': ordered,
        'source_coefficients_evaluated': False, 'quantum_coefficients_evaluated': False,
        'first_image_arithmetic_checked': False, 'higher_differential_decision': False,
        'processor_nanoseconds_before_serialization': time.process_time_ns() - cpu,
        'elapsed_nanoseconds_before_serialization': time.monotonic_ns() - start,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    temporary = out.with_suffix(out.suffix + '.new')
    with temporary.open('xb') as binary:
        with gzip.GzipFile(fileobj=binary, mode='wb', mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding='utf-8') as stream:
                json.dump(packet, stream, separators=(',', ':'))
                stream.write('\n')
    temporary.replace(out)
    result = {key: value for key, value in packet.items() if key != 'groups'}
    result.update(passed=True, packet=str(out.relative_to(ROOT)),
        packet_sha256=digest(out), packet_bytes=out.stat().st_size,
        processor_nanoseconds=time.process_time_ns() - cpu,
        elapsed_nanoseconds=time.monotonic_ns() - start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        reuse_scope='Complete structural inventory only. A continuation must authenticate this full packet, its source version, original hashes and every saved prefix. Final arithmetic and membership remain unexecuted.')
    receipt.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'passed', 'packet_sha256',
        'packet_bytes', 'processor_nanoseconds', 'peak_rss_kib')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--receipt', type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS, (4 * 2**30, 4 * 2**30))
    resource.setrlimit(resource.RLIMIT_CPU, (1700, 1800))
    run(args.out.resolve(), args.receipt.resolve())
