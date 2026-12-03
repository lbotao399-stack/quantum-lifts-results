"""Complete constructive SO11 third-differential task from group and charges.

The candidate is generated from the first Pfaffian path stratum and exact
flavour kernels.  The correction and all target-descent certificates are
generated.  No prior certificate, answer, source vector, dual or rank is read.
"""
from fractions import Fraction
from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent


def run(work, sources=None, charges=(6,6,0,0,0)):
    assert list(charges)==[6,6,0,0,0], 'This frozen complete task requests the sixth glueball target.'
    work=Path(work).resolve();work.mkdir(parents=True,exist_ok=True)
    assert not any(work.iterdir()), 'A new construction requires an empty work directory.'
    started=time.monotonic();stages=[]
    drivers=HERE/'native_inputs'
    manifest=json.loads((HERE/'NATIVE_SOURCE_MANIFEST.json').read_text())
    for entry in manifest:
        data=(HERE/entry['local_path']).read_bytes()
        assert hashlib.sha256(data).hexdigest()==entry['sha256']
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==entry['git_blob_sha1']
    relative=Path('algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync')
    runtime=Path(os.environ.get('N4_TRACE_RUNTIME',str(HERE.parents[1]/relative))).resolve()
    if sources is not None:
        candidate=Path(sources).resolve()/relative
        if candidate.exists():runtime=candidate
    assert (runtime/'sp_environment.py').is_file(), str(runtime)
    runtime_manifest=json.loads((HERE/'RUNTIME_SOURCE_MANIFEST.json').read_text())
    assert tuple(runtime.parts[-len(relative.parts):])==relative.parts, 'Runtime must retain the pinned repository layout.'
    runtime_root=runtime.parents[len(relative.parts)-1]
    for entry in runtime_manifest:
        data=(runtime_root/entry['path']).read_bytes()
        assert hashlib.sha256(data).hexdigest()==entry['sha256']
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==entry['git_blob_sha1']
    env=dict(os.environ,N4_TRACE_RUNTIME=str(runtime),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')

    def call(script,*arguments):
        script=HERE/script;before=time.monotonic();label=f'{len(stages):02d}-{script.stem}'
        print(json.dumps({'stage_started':label}),flush=True)
        with (work/(label+'.log')).open('w') as log:
            subprocess.run([sys.executable,'-u','-B',str(script),*map(str,arguments)],
                           check=True,stdout=log,stderr=subprocess.STDOUT,env=env)
        stages.append({'script':script.name,'sha256':hashlib.sha256(script.read_bytes()).hexdigest(),
                       'wall_seconds':time.monotonic()-before,'log':label+'.log','exit_code':0})
        print(json.dumps({'stage_completed':label,'seconds':stages[-1]['wall_seconds']}),flush=True)

    target=json.dumps(list(charges),separators=(',',':'))
    call('source_projector_native.py','--target',target,'--page',3,'--colours',11,'--out',work/'source-projector.json')
    call('first_image_native.py','--drivers',drivers,'--target',target,'--page',3,'--colours',11,'--out',work/'first-image.json')
    call('full_first_native.py','--drivers',drivers,'--power',charges[0],'--page',3,
         '--colours',11,'--workers',2,'--out',work/'full-first-direct.json')
    call('third_images_native.py','--drivers',drivers,'--colours',11,'--power',charges[0],'--page',3,'--out',work/'third-image.json')
    call('finite_correction_native.py','--drivers',drivers,'--dual',work/'second-native-11.json',
         '--first',work/'first-image.json','--out',work/'finite-correction.json')
    call('terminal_native.py','--drivers',drivers,'--power',charges[0],'--colours',11,'--out',work/'terminal-map.json')
    call('singlet_chain_projection.py','--drivers',drivers,'--out',work/'singlet-chain-projection.json')
    source=json.loads((work/'source-projector.json').read_text())
    first=json.loads((work/'first-image.json').read_text())
    direct=json.loads((work/'full-first-direct.json').read_text())
    third=json.loads((work/'third-image.json').read_text())
    finite=json.loads((work/'finite-correction.json').read_text())
    terminal=json.loads((work/'terminal-map.json').read_text())
    projection=json.loads((work/'singlet-chain-projection.json').read_text())
    assert projection['passed'] and projection['target_fixed']
    assert first['complete'] and third['complete'] and finite['complete'] and terminal['complete']
    assert direct['complete'] and direct['processed_parent_count']==direct['complete_inverse_parents']
    assert direct['complete_quotient_basis']==first['complete_quotient_basis']
    assert list(map(Fraction,direct['colours']['11']['complete_first_trace']))==list(map(Fraction,first['colours']['11']['complete_first_trace']))
    covered=0
    for block in direct['blocks']:
        assert block['range'][0]==covered and block['range'][1]>covered
        covered=block['range'][1]
    assert covered==direct['complete_inverse_parents']
    assert first['colours']['11']['complete_first_trace']==finite['full_first_trace']
    raw=Fraction(third['colours']['11']['raw_third_coordinate'])
    correction=Fraction(finite['finite_correction_pairing'])
    value=raw+correction
    assert value, 'The generated candidate did not produce the requested nonzero differential; continue the candidate search.'
    assert finite['all_homogeneous_recipe_pairings_zero']
    assert finite['lower_full_weight_relation_dimensions']==[0,0]
    result={'passed':True,'group':'SO11','requested_output':'third_differential',
            'complete_native_charges':{'target':list(charges),'source':source['ancestor_charges'],
                                       'source_length':source['pfaffian_degree']-1,
                                       'scalar_flavour_singlet':True,'dotted_singlet':True,
                                       'colour_reflection':'even'},
            'supplied_state':False,'supplied_kernel':False,'supplied_rank':False,'supplied_dual':False,
            'answer_artifacts_read':False,
            'summary':{'source_marker_monomials':source['scalar_marker_monomials'],
                       'source_raising_rank':source['flavour_raising_rank'],
                       'source_candidates_in_first_stratum':source['generated_singlet_dimension'],
                       'first_target_coordinates':first['complete_quotient_dimension'],
                       'first_target_singlets':first['singlet_dimension'],
                       'first_target_direct_inverse_parents':direct['complete_inverse_parents'],
                       'generated_finite_recipes':finite['generated_path_recipe_count'],
                       'complete_lower_relations':finite['character_complete_relation_dimension'],
                       'raw_third_pairing':str(raw),'solved_finite_correction':str(correction),
                       'third_differential':str(value),'terminal_columns':terminal['orthogonal_words']},
            'unprojected_chain':{'O0':'The generated polarized-Pfaffian relation followed by the universal odd-trace primitive.',
                     'O1':'h(R-Q1 O0), where the full commuting equality and all R coefficients are solved in finite-correction.json.',
                     'O2':'-h(Q1 O1); its complete first-jet target has odd total length and zero section.',
                     'O3':'-h(Q1 O2); terminal-map.json verifies every target homotopy column.',
                     'identity':'Q(O0+hbar O1+hbar^2 O2+hbar^3 O3)=('+str(value)+') hbar^3 S^6.',
                     'higher_kernels':'Every allowed correction has one second jet; a bare Q_k for k>=2 requires3k flavour slots on k+1 inputs, but at most k+2 are available. Terminal correction has no flavour slots.'},
            'chain':{'construction':projection['chain_operator_DAG'],
                     'representation_change':projection['representation_change'],
                     'identity':'Apply the finite singlet projector to every coefficient of the unprojected chain. Q of the resulting chain is ('+str(value)+') hbar^3 S^6.'},
            'whole_chain_singlet_projection':{'verified':True,
                     'recipe_sha256':hashlib.sha256((work/'singlet-chain-projection.json').read_bytes()).hexdigest(),
                     'code_sha256':projection['source_script_sha256'],'target_fixed':True},
            'direct_full_first_image_verification':{'verified':True,
                     'sha256':hashlib.sha256((work/'full-first-direct.json').read_bytes()).hexdigest(),
                     'code_sha256':hashlib.sha256((HERE/'full_first_native.py').read_bytes()).hexdigest(),
                     'all_coordinates':direct['complete_quotient_dimension'],
                     'all_inverse_parents':direct['complete_inverse_parents']},
            'homogeneous_scope':finite['homogeneous_scope'],
            'source_inputs':manifest,'native_runtime_inputs':runtime_manifest,'stages':stages,
            'wall_seconds':time.monotonic()-started,
            'child_user_seconds':resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime,
            'child_system_seconds':resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
            'comparison_scope':'Complete constructive third-differential certificate with every lower-page target ambiguity; this is not a classification of every source class at the ancestor charge.',
            'physical_scope':'Native relative holomorphic supercharge convention; the physical operator comparison remains the attributed manuscript hypothesis.'}
    (work/'task-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--sources',type=Path)
    args=parser.parse_args()
    result=run(args.work,args.sources)
    print(json.dumps({k:result[k] for k in ('passed','group','requested_output','summary','wall_seconds')}),flush=True)
