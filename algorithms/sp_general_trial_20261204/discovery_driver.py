"""One-process source-only discovery and complete perturbative decision.

The resource bootstrap authenticates this generic code before reading task
charges.  Runtime definitions are prebuilt without a target; every native
space, product, descendant, candidate and decisive check is constructed
inside run().  No score is awarded by an execution result.
"""
from __future__ import annotations

from hashlib import sha256
import json
import os
from pathlib import Path
import sys
import time
import traceback

from classical_verify import decode_rows
from native_space import native
from primitive import construct
from primitive_verify import verify as verify_primitive
from quantum_lift import CompleteProvider, decide
from quantum_candidate import decide_candidate
from quantum_block_verify import verify as verify_quantum
from quantum_verify import direct_strip_check
from runtime_frame import information as runtime_information
from quantum_inputs import SHA256 as KERNEL_SHA256, SOURCES as KERNEL_SOURCES, PIN as KERNEL_PIN


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def source_inventory():
    paths = {Path(__file__).resolve()}
    paths.update(Path(__file__).with_name(name) for name in
                 ('identity_cohomology.py', 'runtime_frame.py', 'runtime_frame.cpp'))
    paths.add(native.RUNTIME / 'work/cluster-next-v2.nosync/work/upstream/q2bmn.py')
    paths.add(native.RUNTIME / 'work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/q1.py')
    for module in tuple(sys.modules.values()):
        value = getattr(module, '__file__', None)
        if value:
            path = Path(value).resolve()
            if path.is_relative_to(native.ROOT) and path.suffix == '.py':
                paths.add(path)
    paths.update(native.ROOT / row['path'] for row in native.source_inputs())
    return [{'path': str(path.relative_to(native.ROOT)), 'sha256': digest(path),
             'bytes': path.stat().st_size} for path in sorted(paths)]


def reviewed_family_provider(rank, weight, length):
    """Authenticate the reviewed historical input; never infer empty coverage."""
    path = Path(os.environ['SP_GENERAL_FAMILY_COVERAGE']).resolve(strict=True)
    expected = os.environ['SP_GENERAL_FAMILY_COVERAGE_SHA256']
    assert len(expected) == 64 and digest(path) == expected
    coverage = json.loads(path.read_text())
    assert coverage['schema'] in ('reviewed-public-family-input-v1', 'known-sp3-control-family-input-v1')
    assert coverage['group'] == 'Sp' and coverage['rank'] == rank
    assert tuple(coverage['weight_dot_first']) == tuple(weight) and coverage['length'] == length
    assert coverage['all_positive_descendants_required'] is True
    assert coverage['all_proper_products_required'] is True
    assert coverage['complete_formal_image_required'] is True
    if coverage['schema'] == 'known-sp3-control-family-input-v1':
        assert rank == 3 and coverage['no_discovery_claim'] is True
    if coverage['same_group_additional_known_nonformal_images']:
        raise NotImplementedError('Applicable frozen native families require a source-only recipe provider')
    return {'coverage': coverage, 'images': []}


def run(task: dict, workdir: Path):
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    assert not any(workdir.iterdir()), 'Discovery must start in a fresh computation directory'
    start = time.monotonic_ns()
    stages = []

    def checkpoint(stage, **details):
        row = {'stage': stage, 'wall_ns_from_driver_start': time.monotonic_ns() - start, **details}
        stages.append(row)
        native.save_json(workdir / 'PROGRESS.json', {'stages': stages})
        print(json.dumps(row, sort_keys=True), flush=True)

    result = {'scientific_status': 'unknown', 'decisive_check_passed': False,
              'outcome': 'incomplete', 'scientific_points_awarded': 0,
              'formal_perturbative_scope_only': True,
              'physical_or_instanton_claim': False}
    try:
        forbidden = {'candidate', 'known_rank', 'known_answer', 'relation_matrix', 'dual',
                     'correction_chain', 'archive', 'prior_output', 'cached_frame'}
        assert not forbidden.intersection(task)
        assert task['group'] == 'Sp'
        rank, weight, length = task['rank'], tuple(task['weight_dot_first']), task['length']
        assert isinstance(rank, int) and rank >= 2
        assert len(weight) == 5 and all(isinstance(value, int) and value >= 0 for value in weight)
        assert weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]
        assert isinstance(length, int) and length >= 2
        control = task.get('control_only', False)
        assert isinstance(control, bool)
        if control:
            assert rank == 3
        runtime = runtime_information()
        assert runtime is not None and runtime['task_time_compilation'] is False
        assert os.environ.get('SP_GENERAL_REQUIRE_RUNTIME_FRAME') == '1'
        kernel_source = Path(os.environ['SP_GENERAL_QUANTUM_SOURCE']).resolve(strict=True)
        kernel_inputs = []
        for name, expected in KERNEL_SHA256.items():
            path = kernel_source / name
            assert digest(path) == expected
            kernel_inputs.append({'name': name, 'sha256': expected, 'origin_commit': KERNEL_PIN,
                                  'origin_path': KERNEL_SOURCES[name], 'bytes': path.stat().st_size})
        families = reviewed_family_provider(rank, weight, length)
        if not control:
            assert families['coverage']['schema'] == 'reviewed-public-family-input-v1'
        initial_sources = source_inventory()
        native.save_json(workdir / 'SOURCE_START.json', initial_sources)
        native.save_json(workdir / 'TASK.json', task)
        native.save_json(workdir / 'RUNTIME_DEPENDENCY.json', runtime)
        native.save_json(workdir / 'KERNEL_INPUTS.json', kernel_inputs)
        checkpoint('authenticated source-only task', group='Sp', rank=rank, weight=weight, length=length)

        live = {}
        packet = construct(rank, weight, length, workdir / 'primitive', reviewed_family_provider,
                           first_identity_reduction=task.get('first_identity_reduction', False),
                           cohomology_method='identity', live_context=live)
        primitive_check = verify_primitive(workdir / 'primitive', families['coverage'], reviewed_family_provider)
        assert primitive_check['passed']
        count = packet['primitive_fortuity_dimension_given_family_coverage']
        assert count == len(packet['native_representatives'])
        checkpoint('complete primitive quotient independently verified', candidates=count)
        result.update(group='Sp', rank=rank, weight_dot_first=weight, length=length,
                      primitive_candidates=count, primitive_check=primitive_check,
                      family_coverage_sha256=os.environ['SP_GENERAL_FAMILY_COVERAGE_SHA256'],
                      candidate_lineage_review_required=bool(count), control_only=control)

        if not count:
            result.update(scientific_status='complete', decisive_check_passed=True,
                          outcome='complete_negative', quantum_decisions=[],
                          quantum_stage_reason='No class survives the complete primitive quotient',
                          discovery_eligible=False)
        else:
            provider = CompleteProvider(rank, workdir / 'quantum', checkpoint,
                                        cohomology_method='identity', kernel_source=kernel_source)
            provider.adopt_current_run(live['highest'])
            block = decide(provider, weight, length)
            candidates = []
            for index, polynomial in enumerate(decode_rows(packet['native_representatives'])):
                decision = decide_candidate(provider, weight, length, polynomial, block,
                                             'candidate-' + str(index))
                assert decision['status'] in ('outgoing_lift', 'incoming_boundary', 'all_order_survivor')
                candidates.append(decision)
                checkpoint('literal primitive has a complete quantum decision',
                           candidate=index, status=decision['status'], first_page=decision['first_page'])
            quantum_check = verify_quantum(provider, block, candidates)
            assert quantum_check['passed'] and len(quantum_check['candidates']) == count
            if task.get('direct_matrix_control', False):
                assert control, 'Whole-matrix comparison is a known-control option'
                assert direct_strip_check(provider, weight, length, block)['passed']
            result.update(scientific_status='complete', decisive_check_passed=True,
                          outcome='complete_candidate_decisions', quantum_check=quantum_check,
                          quantum_decisions=[{'candidate': i, 'status': row['status'],
                                             'first_page': row['first_page'],
                                             'native_candidate_sha256': row['native_candidate_sha256']}
                                            for i, row in enumerate(candidates)],
                          discovery_eligible=False,
                          discovery_eligibility_reason='Historical lineage and scientific gate review are external to execution')
        for source in initial_sources:
            assert digest(native.ROOT / source['path']) == source['sha256'], 'Executed source changed'
        assert all(digest(kernel_source / row['name']) == row['sha256'] for row in kernel_inputs)
        native.save_json(workdir / 'SOURCE_END.json', source_inventory())
        checkpoint('all requested decisive checks complete', outcome=result['outcome'])
    except BaseException as error:
        result.update(scientific_status='unknown', decisive_check_passed=False,
                      outcome='incomplete', failure_type=type(error).__name__,
                      failure=str(error), traceback=traceback.format_exc(),
                      completed_stages=stages)
        print(result['traceback'], file=sys.stderr, flush=True)
    result['driver_wall_ns'] = time.monotonic_ns() - start
    result['scientific_points_awarded'] = 0
    native.save_json(workdir / 'DISCOVERY_RESULT.json', result)
    return result
