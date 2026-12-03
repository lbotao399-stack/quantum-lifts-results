#!/usr/bin/env python3
"""Execute the registered complete classical blocks through one common engine."""
import argparse
import hashlib
import json
import platform
import resource
import sys
import time
from fractions import Fraction
from pathlib import Path

import flint
from engine import Engine, add_poly, clean, q_letter
from gauge_inputs import INPUTS
from collections import defaultdict

HERE=Path(__file__).resolve().parent
VENDOR=Path('algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor')


def serial(value):
    if isinstance(value,Fraction):return str(value)
    if isinstance(value,dict):return {key:serial(v) for key,v in value.items()}
    if isinstance(value,(list,tuple)):return [serial(x) for x in value]
    return value


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def native_comparison(engine, blocks, reference_root):
    vendor=reference_root/VENDOR
    sys.path.insert(0,str(vendor))
    from fortuity.full.letters import Q_letter
    from fortuity.full.words import Q_multi
    controls=0
    letter_controls=0
    for block in blocks:
        for letter in block['letters']:
            assert q_letter(letter)==Q_letter(letter)
            letter_controls+=1
        for space in block['content_spaces']:
            for word in space['candidates']:
                expected=defaultdict(Fraction)
                for output,coefficient in Q_multi(word).items():
                    add_poly(expected,engine.evaluate(output),coefficient)
                actual=engine.differential(engine.evaluate(word))
                assert actual==clean(expected)
                controls+=1
    return {'complete_candidate_Q0_comparisons':controls,'native_letter_rule_comparisons':letter_controls,
            'reference_files':{str(VENDOR/'fortuity/full'/name):sha(vendor/'fortuity/full'/name)
                               for name in ['letters.py','words.py']},
            'limit':'The native superfield Q0 formula is an inherited mathematical input; color-component algebra and completeness are independently rebuilt.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--groups',nargs='+',choices=sorted(INPUTS),default=['SU3','SO7','G2'])
    parser.add_argument('--reference-root',type=Path,required=True)
    parser.add_argument('--output',type=Path,default=HERE/'results.json')
    args=parser.parse_args()
    registration=json.loads((HERE/'REGISTER.json').read_text())
    start=time.monotonic_ns()
    groups=[]
    for name in args.groups:
        print('Computing complete native blocks:',name,flush=True)
        then=time.monotonic_ns()
        data=INPUTS[name]()
        engine=Engine(data)
        blocks=[]
        for task in registration['complete_tasks']:
            charges=tuple(task['theta_degrees']+task['dotted_degrees'])
            block=engine.run_block(charges)
            assert [b['length'] for b in block['blocks']]==task['all_lengths']
            blocks.append(block)
        comparison=native_comparison(engine,blocks,args.reference_root)
        group={'group':name,'defining_representation':data['defining_representation'],
               'adjoint_dimension':engine.dimension,'input_basis':data['basis'],
               'input_basis_sha256':hashlib.sha256(json.dumps(serial(data['basis']),separators=(',',':')).encode()).hexdigest(),
               'controls':engine.controls,'blocks':blocks,'native_comparison':comparison,
               'elapsed_nanoseconds':time.monotonic_ns()-then}
        groups.append(group)
        print(name,[(b['charges'],[x['dimension'] for x in b['blocks']],
                    [x['rank_out'] for x in b['blocks']],
                    [x['cohomology_dimension'] for x in b['blocks']]) for b in blocks],flush=True)
    usage=resource.getrusage(resource.RUSAGE_SELF)
    result={'status':'passed','gate_candidate':'L-C09','registration_sha256':sha(HERE/'REGISTER.json'),
            'shared_engine_sha256':sha(HERE/'engine.py'),'gauge_inputs_sha256':sha(HERE/'gauge_inputs.py'),
            'runner_sha256':sha(HERE/'run.py'),'python':platform.python_version(),'python_flint':flint.__version__,
            'groups':groups,'elapsed_nanoseconds':time.monotonic_ns()-start,
            'user_cpu_seconds':usage.ru_utime,'system_cpu_seconds':usage.ru_stime,
            'peak_rss_kib':usage.ru_maxrss,
            'scope':'Complete classical native blocks only; no score is changed here. Q1 or physical-loop claims are not part of this receipt.'}
    args.output.write_text(json.dumps(serial(result),ensure_ascii=False,indent=2)+'\n')
    print('Receipt:',args.output,flush=True)


if __name__=='__main__':main()
