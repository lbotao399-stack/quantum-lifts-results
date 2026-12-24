"""Authenticate the already executed complete independent structural inventory.

No producer module, native coefficient or inverse-parent search is executed.
The separate root execution has its own immutable full packet and receipt.
"""
from hashlib import sha256
import gzip
import json

from first_image_inventory import require, word_from_json


PACKET = 'algorithms/higher_lifts_20261211/so19-independent-transform-inventory.json.gz'
PACKET_HASH = 'cd82d6c04fb4dc13c00040133109137459ac1680149e67d5b6d88b01241c71a0'
REVIEW = 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/independent-transform-inventory-review.json'
REVIEW_HASH = 'e6e4f0713e1afdf0155ca4b35ec2a5f9b1b552807809ae5c4e2217ad8e8e6807'
PARENT_HASH = '1dd529cbc06625a03eb411e7426ef8aa7e26ac85f15b93f3601b967986239ecc'
TRANSFORM_HASH = '54557ae67e5d1aa19cfc3a4dc4a4c12404f88dccf6e0badacdd20b1b3c59ede0'


def authenticate(root, coordinates, joint_hash, joint_review_hash):
    files = {}

    def compact_digest(value):
        checksum = sha256()
        for piece in json.JSONEncoder(separators=(',', ':')).iterencode(value):
            checksum.update(piece.encode('utf-8'))
        return checksum.hexdigest()

    def read(name, expected, compressed=False):
        path = (root / name).resolve()
        require(path.is_relative_to(root.resolve()), 'An inventory path leaves the repository')
        raw = path.read_bytes()
        require(sha256(raw).hexdigest() == expected, 'An independent inventory file changed: ' + name)
        files[name] = expected
        return json.loads(gzip.decompress(raw) if compressed else raw)

    review = read(REVIEW, REVIEW_HASH)
    packet = read(PACKET, PACKET_HASH, True)
    require(review['passed'] is True and review['packet'] == PACKET
            and review['packet_sha256'] == PACKET_HASH,
            'The complete independent inventory review does not authenticate its packet')
    for value in (review, packet):
        require(value['status'] == 'complete_independent_structural_inventory'
                and value['source_parameters'] == {'N': 19, 'p': 10, 'r': 5}
                and value['joint_frame_sha256'] == joint_hash
                and value['joint_frame_review_sha256'] == joint_review_hash
                and value['coordinates'] == coordinates
                and value['source_snapshot_before'] == value['source_snapshot_after']
                and value['source_coefficients_evaluated'] is False
                and value['quantum_coefficients_evaluated'] is False
                and value['first_image_arithmetic_checked'] is False
                and value['higher_differential_decision'] is False,
                'The independent structural execution has a different scope')
    require(packet['source_snapshot_before'] == review['source_snapshot_before']
            and packet['coverage'] == review['coverage'],
            'The complete inventory and its independently executed receipt differ')
    for name, expected in review['source_snapshot_before'].items():
        path = (root / name).resolve()
        require(path.is_relative_to(root.resolve()) and sha256(path.read_bytes()).hexdigest() == expected,
                'An independent inventory source or complete frame changed: ' + name)
        files[name] = expected
    coverage = packet['coverage']
    require(coverage == {
        'complete_inverse_parent_count': 268443,
        'odd_active_trace_zero_parents': 0,
        'negative_stabilizer_parents': 9,
        'retained_parent_transform_count': 268434,
        'quantum_action_orbit_count': 109393,
        'ordered_representative_count': 805,
        'complete_inverse_parent_sha256': PARENT_HASH,
        'complete_parent_transform_sha256': TRANSFORM_HASH},
        'The complete independent counts or original hashes differ')
    groups = packet.pop('groups')
    require(compact_digest(groups) == TRANSFORM_HASH, 'The retained transformation table changed')
    decoded = {}
    previous = None
    group_count = len(groups)
    for position, (encoded, transformations) in enumerate(groups):
        parent = word_from_json(encoded)
        require(previous is None or previous < parent, 'The complete orbit order repeats or decreases')
        require(transformations and all(sorted(permutation) == [0, 1, 2]
                and type(swap) is int and swap in (0, 1) for permutation, swap in transformations),
                'An independently saved parent transformation is invalid')
        previous = parent
        decoded[parent] = [(tuple(permutation), swap) for permutation, swap in transformations]
        groups[position] = None
    del groups
    require(len(decoded) == group_count == coverage['quantum_action_orbit_count']
            and sum(map(len, decoded.values())) == coverage['retained_parent_transform_count'],
            'The full independently saved orbit/parent inventory is incomplete')
    require(compact_digest(list(decoded.items())) == TRANSFORM_HASH,
            'Decoding changed the complete independently saved transformation table')
    summary = {'packet_path': PACKET, 'packet_sha256': PACKET_HASH,
        'review_path': REVIEW, 'review_sha256': REVIEW_HASH,
        'independent_execution_source_snapshot': review['source_snapshot_before'],
        'independent_execution_processor_nanoseconds': review['processor_nanoseconds'],
        'independent_execution_elapsed_nanoseconds': review['elapsed_nanoseconds'],
        'independent_execution_peak_rss_kib': review['peak_rss_kib'],
        'complete_inventory_reconstructed_by_separate_root_execution': True,
        'structural_inventory_recomputed_in_this_arithmetic_run': False,
        'complete_retained_transformation_table_authenticated': True,
        'scope': 'Reuse of the already executed complete independent 268443-parent structural inventory. Source/Q1 coefficients and first-image arithmetic were not evaluated by that structural execution.'}
    return decoded, coverage, summary, files
