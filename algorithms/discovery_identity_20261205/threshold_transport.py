"""Exact generic parent transport of a certified symplectic companion class.

No class is assumed to exist. The caller supplies an already complete
one-dimensional companion quotient, its exact relation, primitive and dual.
All native odd operators are the existing pinned suspended operators.
"""
from collections import Counter
from fractions import Fraction
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

import identity_source as source
import highest_preimage
import universal_cartan

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/sp4_discovery_20261204'))
import super_transport
import casimir_omega
from sp3_verify import q_literal, raising_literal

native = source.native


def read(path):
    path = Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == '.gz' else path.read_text())


def decode_rational(rows):
    return {native.decoded(word): Fraction(value) for value, word in rows if Fraction(value)}


def validate_quotient_binding(rank, relation, detector, packet):
    receipt = packet['receipt']
    if (receipt.get('rank'), tuple(receipt.get('weight', [])), receipt.get('source_length'),
        receipt.get('fortuitous_dimension'), receipt.get('status')) != (
            rank, (3, 3, 2 * rank - 1, 0, 0), 2 * rank + 3, 1, 'proved-relation-quotient'):
        raise ValueError('The certified complete quotient does not match this companion sector')
    representatives = packet.get('fortuitous_relation_representatives', [])
    detectors = packet.get('identity_boundary_separating_functionals', [])
    if len(representatives) != 1 or len(detectors) != 1:
        raise ValueError('A complete one-dimensional relation/dual packet is required')
    if relation != decode_rational(representatives[0]) or detector != decode_rational(detectors[0]):
        raise ValueError('The supplied relation and dual must equal their certified packet entries')
    return True


def transport(rank, primitive, relation, detector, outdir, *, quotient_packet):
    if rank < 3:
        raise ValueError('The native discovery domain starts at symplectic rank three')
    validate_quotient_binding(rank, relation, detector, quotient_packet)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    weight = (3, 3, 2 * rank - 1, 0, 0)
    parent_weight = (1, 1, 2 * rank - 1, 2, 2)
    if q_literal(primitive) != relation:
        raise ValueError('The complete companion primitive does not match its identity relation')
    if any(raising_literal(relation, op) for op in (1, 2, 3)):
        raise ValueError('The companion relation must be exactly highest weight')
    if q_literal(relation) or universal_cartan.cartan(relation):
        raise ValueError('The connecting relation must be a full stable boundary')
    def pairing(row):
        return sum((detector.get(word, 0) * value for word, value in row.items()), Fraction(0))
    if pairing(relation) != 1:
        raise ValueError('Use the complete quotient dual normalized to its recorded relation')
    casimir_relation = casimir_omega.casimir(relation)
    if any(raising_literal(casimir_relation, op) for op in (1, 2, 3)):
        raise AssertionError('The full native Casimir failed highest-weight preservation')
    eigenvalue = pairing(casimir_relation)
    diagrams = [(3, 3) + (1,) * (2 * rank - 1),
                (4, 3) + (1,) * (2 * rank - 2),
                (4, 4) + (1,) * (2 * rank - 3)]
    eigenvalues = [casimir_omega.casimir_eigenvalue(diagram) for diagram in diagrams]
    if eigenvalue not in eigenvalues:
        raise source.Unresolved('Measured class Casimir is outside the complete companion branching')
    selected = diagrams[eigenvalues.index(eigenvalue)]
    if selected != diagrams[-1]:
        raise source.Unresolved('The companion class is not in the parent module covered by this transport')
    order = ((1, 0), (1, 1), (2, 0), (2, 1))
    parent, parent_relation, stages = primitive, relation, []
    for index, (flavour, dotted) in enumerate(order):
        parent = super_transport.apply(parent, flavour, dotted)
        parent_relation = super_transport.apply(parent_relation, flavour, dotted)
        stages.append({'stage': 'forward', 'step': index + 1,
                       'cochain_terms': len(parent), 'identity_terms': len(parent_relation)})
    # Four odd maps commute with Q0. Even highest projection also commutes.
    parent = highest_preimage.highest(parent, parent_weight, native)
    parent_relation = highest_preimage.highest(parent_relation, parent_weight, native)
    if not parent or q_literal(parent) != parent_relation:
        raise AssertionError('The full literal parent Q0 does not equal its transported finite identity')
    if any(raising_literal(parent, op) for op in (1, 2, 3)):
        raise AssertionError('The explicit parent failed a full highest-weight equation')
    returned = parent_relation
    for flavour, dotted in reversed(order):
        returned = super_transport.apply(returned, flavour, dotted, reverse=True)
    returned = highest_preimage.highest(returned, weight, native)
    return_pairing = pairing(returned)
    if not return_pairing:
        raise source.Unresolved('Exact reverse class pairing is zero; no nonzero parent certified')
    payload = {'parent': source.encode(parent), 'parent_identity': source.encode(parent_relation),
               'returned_identity': source.encode(returned), 'companion_dual': source.encode(detector)}
    digest = native.save_json(outdir / 'parent_packet.json.gz', payload)
    receipt = {'schema': 'generic-symplectic-parent-transport-v1', 'passed': True, 'rank': rank,
        'companion_weight': weight, 'parent_weight': parent_weight, 'length': 2 * rank + 3,
        'complete_companion_quotient_dimension_assumed_from_input': 1,
        'measured_class_Casimir': str(eigenvalue), 'complete_possible_Casimirs': eigenvalues,
        'selected_coordinate_diagram': selected, 'forward_order': order,
        'reverse_class_pairing': str(return_pairing), 'parent_terms': len(parent),
        'parent_identity_terms': len(parent_relation), 'stages': stages,
        'full_independent_literal_parent_Q0_equal': True,
        'all_parent_raising_equations_zero': True,
        'finite_identity_provenance': 'Four exact native equivariant odd actions and the existing even highest projector applied to the certified finite identity.',
        'parent_separator': 'Apply literal Q0, four reverse odd actions in reverse order, the exact companion highest projector, and the supplied complete relation dual; divide by the recorded nonzero reverse pairing.',
        'separates_finite_boundaries_identities_and_stable_specializations': True,
        'proper_product_argument': 'REVIEW_PRIMITIVE_ROUTE.md section1, with the unchanged finite ideal and stable specialization criterion.',
        'translation_predecessors_still_required': [[1, 0, 2 * rank - 1, 2, 2], [1, 1, 2 * rank - 2, 2, 2]],
        'primitive_or_novelty_claim_without_predecessor_decisions': False,
        'quantum_lift_claim': False, 'packet_sha256': digest,
        'wall_ns': time.monotonic_ns() - started, 'CPU_ns': time.process_time_ns() - cpu,
        'peak_rss_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'source_sha256': {str(p.relative_to(ROOT)): native.sha256(p) for p in (
            Path(__file__), Path(super_transport.__file__), Path(casimir_omega.__file__),
            Path(highest_preimage.__file__), ROOT / 'algorithms/native_solver_20261204/sp3_verify.py')}}
    native.save_json(outdir / 'receipt.json', receipt)
    print(json.dumps(receipt, sort_keys=True), flush=True)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rank', type=int, required=True)
    parser.add_argument('--primitive', type=Path, required=True)
    parser.add_argument('--relation', type=Path, required=True)
    parser.add_argument('--quotient', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    q = read(args.quotient)
    if q['receipt']['fortuitous_dimension'] != 1:
        raise ValueError('This transport route requires the complete one-dimensional companion quotient')
    primitive = decode_rational(read(args.primitive)['primitive'])
    relation = decode_rational(read(args.relation)['polynomial'])
    detector = decode_rational(q['identity_boundary_separating_functionals'][0])
    transport(args.rank, primitive, relation, detector, args.output, quotient_packet=q)
