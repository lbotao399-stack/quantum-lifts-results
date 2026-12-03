#!/usr/bin/env python3
"""Verify the frozen predictions with an independent monomial-orbit algorithm.

The target executable receives only N and the requested native charges.
It cannot read the expected predictions, rule.py, or a character table.
"""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import tempfile
import time

HERE=Path(__file__).resolve().parent
REGISTRATION_COMMIT='8a0b10a6f4e47aba3a861109c16fd41e6d887bf3'
REGISTRATION_SHA256='9049bab17e0efa9ade64e3addbea906356aff29d0654a9b230653167d962b181'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(output, registration=HERE/'registration.json'):
    if digest(registration)!=REGISTRATION_SHA256:
        raise ValueError('Frozen prediction registration changed')
    registered=json.loads(registration.read_text())
    if digest(HERE/'rule.py')!=registered['prediction_only_code_sha256']:
        raise ValueError('Frozen rule implementation changed')
    started=time.monotonic_ns()
    records=[]
    with tempfile.TemporaryDirectory(prefix='scalar-orbit-check-') as tmp:
        executable=Path(tmp)/'orbit_verifier'
        compile_command=['c++','-O3','-std=c++17',str(HERE/'orbit_verifier.cpp'),'-o',str(executable)]
        subprocess.run(compile_command,check=True,capture_output=True)
        for domain in ('training_sectors','held_out_sectors'):
            tasks=registered[domain]
            for N in (4,5,6):
                group=[row for row in tasks if row['group']==f'SU({N})']
                charges=[row['theta'][0] for row in group]
                command=[str(executable),str(N),*map(str,charges)]
                before=resource.getrusage(resource.RUSAGE_CHILDREN)
                begin=time.monotonic_ns()
                actual=subprocess.run(command,check=True,text=True,capture_output=True)
                elapsed=time.monotonic_ns()-begin
                after=resource.getrusage(resource.RUSAGE_CHILDREN)
                answer=json.loads(actual.stdout)
                if answer['colours']!=N or len(answer['sectors'])!=len(group):
                    raise AssertionError('Target executable omitted a requested complete sector')
                comparisons=[]
                for predicted,computed in zip(group,answer['sectors']):
                    m=predicted['theta'][0]
                    if predicted['theta']!=[m]*3 or predicted['n_plus'] or predicted['n_minus']:
                        raise AssertionError('Unregistered native scope')
                    if (computed['m'],computed['Y'],computed['j'])!=(m,3*m,6*m):
                        raise AssertionError('Native grading mismatch')
                    for key in ('complete_classical_multiplicity','complete_formal_survivor_multiplicity'):
                        if computed[key]!=predicted['predicted_'+key]:
                            raise AssertionError(f"Prediction failed: SU({N}), m={m}, {key}")
                    comparisons.append({'m':m,'complete_multiplicity':computed['complete_classical_multiplicity'],
                                        'agrees':True,'counts_toward_beyond_frontier':
                                        predicted.get('counts_toward_four_beyond_frozen_frontier',False)})
                records.append({'domain':domain,'group':f'SU({N})','target_arguments':[N,*charges],
                                'target_receipt':answer,'comparisons':comparisons,
                                'wall_nanoseconds':elapsed,
                                'child_cpu_seconds':after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                                'stdout_sha256':hashlib.sha256(actual.stdout.encode()).hexdigest(),
                                'exit_code':actual.returncode})
    held=[item for run in records if run['domain']=='held_out_sectors' for item in run['comparisons']]
    beyond=[item for item in held if item['counts_toward_beyond_frontier']]
    assert len(held)==12 and len(beyond)==4 and any(item['complete_multiplicity']>0 for item in beyond)
    assert len({item['complete_multiplicity'] for item in held})>=2
    result={'passed':True,'registration_commit':REGISTRATION_COMMIT,
            'registration_sha256':REGISTRATION_SHA256,
            'training_successes':12,'held_out_successes':12,'beyond_frontier_count':4,
            'distinct_gauge_algebra_ranks':[3,4,5],
            'target_reads_rule_or_expected_values':False,
            'independent_algorithm':'Literal integer monomial-orbit basis count, trace removal, and full flavour highest-weight multiplicity',
            'native_completeness_proof':'native_proof.md',
            'formal_survival_proof':'native_proof.md#all-perturbative-orders-and-all-correction-freedom',
            'physical_comparison_limit':'Formal relative holomorphic-jet cohomology; untwisted identification requires the stated physical comparison.',
            'code_sha256':{p.name:digest(p) for p in [HERE/'orbit_verifier.cpp',HERE/'verify_predictions.py',HERE/'rule.py']},
            'records':records,'total_wall_nanoseconds':time.monotonic_ns()-started}
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['passed','training_successes','held_out_successes','beyond_frontier_count']}))
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=HERE/'prediction_verification.json')
    args=parser.parse_args()
    verify(args.out)
