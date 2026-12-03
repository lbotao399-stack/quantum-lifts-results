"""Single complete entry; harder tasks require the frozen implementation seal."""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import resource
import time
import traceback


HERE = Path(__file__).resolve().parent


def snapshot():
    return {path.name: sha256(path.read_bytes()).hexdigest()
            for path in sorted(HERE.iterdir())
            if path.suffix in ('.py', '.cpp') or path.name == 'mathematical-inputs.json'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power', type=int, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--implementation-registration', type=Path)
    parser.add_argument('--construction-only', action='store_true')
    args = parser.parse_args()
    if args.power < 6 or not __debug__:
        raise ValueError('Assertions and p>=6 are mandatory.')
    initial = snapshot()
    if args.power not in (6, 7, 8):
        if args.implementation_registration is None:
            raise RuntimeError('A remotely sealed implementation supplement is required before a harder-task computation.')
        registration = json.loads(args.implementation_registration.read_text())
        if not registration.get('remote_commit') or registration.get('source_sha256') != initial:
            raise RuntimeError('The implementation seal is missing or does not match these exact sources.')
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        raise ValueError('The complete entry needs an empty work directory.')
    (work / 'source-snapshot.json').write_text(json.dumps(initial, indent=2) + '\n')
    started = time.monotonic()
    from authenticate import inputs, loaded_sources
    authenticated = inputs()
    (work / 'authenticated-inputs.json').write_text(json.dumps(authenticated, indent=2) + '\n')
    try:
        from construction import construct
        result = construct(args.power, work)
        if not args.construction_only:
            from verify import verify
            verified = verify(work)
            assert verified['passed']
            from mutation_checks import run as check_mutations
            negative = check_mutations(work)
            assert negative['passed']
        else:
            verified = None
            negative = None
    except BaseException:
        failure = {'status': 'failed', 'power': args.power,
                   'source_sha256': initial, 'wall_seconds': time.monotonic() - started,
                   'traceback': traceback.format_exc(), 'score_claim': 0,
                   'scientific_scope': 'A failed selected-source construction or software check is not a complete no-d3 or no-lift decision.'}
        (work / 'failure.json').write_text(json.dumps(failure, indent=2) + '\n')
        raise
    if initial != snapshot():
        raise RuntimeError('Source changed during computation; no frozen receipt can be accepted.')
    receipt = {'status': 'passed' if verified else 'construction_only_pending_verification',
               'power': args.power, 'colours': args.power + 5,
               'source_sha256': initial,
               'certificate_sha256': sha256((work / 'certificate.json').read_bytes()).hexdigest(),
               'independent_verification': bool(verified),
               'targeted_corruptions_rejected': negative['corruptions_rejected'] if negative else 0,
               'wall_seconds': time.monotonic() - started,
               'self_user_seconds': resource.getrusage(resource.RUSAGE_SELF).ru_utime,
               'self_system_seconds': resource.getrusage(resource.RUSAGE_SELF).ru_stime,
               'child_user_seconds': resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime,
               'child_system_seconds': resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
               'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               'child_peak_rss_kib': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
               'sum_of_separate_self_and_child_rss_high_water_marks_kib': (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                                                                         + resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
               'memory_scope': 'Separate process and child high-water marks. Their sum is not an aggregate simultaneous process-tree peak; compiler descendants can overlap. No memory-gate credit is claimed.',
               'authenticated_inputs': authenticated,
               'loaded_mathematical_sources': loaded_sources(),
               'performance_gate_claim': False}
    (work / 'execution.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({'status': receipt['status'], 'power': args.power,
                      'third_differential': result['third_differential_in_original_S_convention']}), flush=True)


if __name__ == '__main__':
    main()
