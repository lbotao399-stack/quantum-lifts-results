"""Check the complete three-task receipt bundle and its source/artifact binding.

This is an assembly check. The independent mathematical verifiers and reviews
are retained separately; this script does not replace their decisive operations.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]


def read(path):
    data=Path(path).read_bytes()
    return json.loads(gzip.decompress(data) if str(path).endswith('.gz') else data)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def run():
    receipts=HERE/'receipts'
    su=read(receipts/'su3-task.json')
    sp=read(receipts/'sp3-result.json')
    so=read(receipts/'so11-construction.json')
    assert all(row['passed'] for row in (su,sp,so))
    assert not su['answer_artifacts_read'] and not so['answer_artifacts_read']
    assert not sp['imported_answer_data']
    for result in (su,so):
        assert not any(result[name] for name in ('supplied_state','supplied_kernel','supplied_rank','supplied_dual'))
    for stage in su['stages']:
        assert stage['exit_code']==0 and digest(ROOT/stage['script'])==stage['sha256']
    orthogonal=ROOT/'algorithms/orthogonal_extremal_first_20261203'
    for stage in so['stages']:
        assert stage['exit_code']==0 and digest(orthogonal/stage['script'])==stage['sha256']

    su_exact=read(receipts/'su3-exact.json')
    su_independent=read(receipts/'su3-independent.json')
    assert su_exact['verified'] and su_exact['rational_rank_recalculation']
    assert su_independent['independent_implementation']
    assert su_independent['full_target_coordinates_checked']==su['summary']['target_finite']
    assert su_independent['full_polynomial_residual_nonzero']==0
    assert su_independent['representative_dual_pairing']==1
    factors=read(receipts/'su3-proper-factors.json')
    parity=read(receipts/'su3-complete-parity-channels.json')
    assert factors['passed'] and factors['all_factors_exhausted_by_closed_native_products']
    assert parity['passed'] and parity['complete_parity_channels']==len(parity['channels'])
    assert parity['zero_product_channels']+parity['surviving_product_channels']==len(parity['channels'])
    assert digest(HERE/'parity_channels.py')==parity['code_sha256']
    su_dimension=su['summary']['source_finite']-su['summary']['incoming_rank']-su['summary']['outgoing_rank']
    assert su_dimension==su['summary']['cohomology']
    assert su_dimension-su['summary']['proper_products']==su['summary']['ring_generator_quotient']
    for name,entry in read(HERE/'data/su3/manifest.json').items():
        if (HERE/'data/su3'/name).is_file():
            assert digest(HERE/'data/su3'/name)==entry['sha256']

    sp_execution=read(receipts/'sp3-execution.json')
    sp_independent=read(receipts/'sp3-independent.json')
    assert sp_execution['passed'] and sp_execution['fresh_construction']
    assert not sp_execution['imported_scientific_answer_data']
    sp_directory=ROOT/'algorithms/autonomous_sp3_20261204'
    for name,expected in sp_execution['solver_source_sha256'].items():
        assert digest(sp_directory/name)==expected
    assert sp_independent['passed'] and sp_independent['integer_overflow_excluded']
    assert not any(sp_independent[name] for name in ('imports_construction_code','imports_native_differential','imports_native_frame_or_wedge_table'))
    for name,expected in sp_independent['hashes'].items():
        assert digest(sp_directory/'data'/name)==expected
    assert sp_independent['complete_target_integer_coordinates']==sp['finite_dimensions']['10']
    assert sp['finite_dimensions']['9']-sp['finite_incoming_rank']-sp['finite_outgoing_rank']==sp['finite_classical_cohomology_dimension']
    assert sp['stable_outgoing_rank']-sp['finite_outgoing_rank']-sp['source_relation_image_rank']==sp['complete_fortuitous_quotient_dimension']

    direct=read(orthogonal/'full-first-direct.json')
    assert direct['complete'] and not direct['omission_theorem_used']
    assert direct['processed_parent_count']==direct['complete_inverse_parents']
    previous=0
    for block in direct['blocks']:
        assert block['range'][0]==previous and block['range'][1]>previous
        previous=block['range'][1]
    assert previous==direct['complete_inverse_parents']
    for colour,record in direct['colours'].items():
        reconstructed=[Fraction(0) for _ in direct['complete_quotient_basis']]
        for block in direct['blocks']:
            for index,coefficient in block['coordinates'][colour]:
                reconstructed[index]+=Fraction(coefficient)
        assert reconstructed==list(map(Fraction,record['complete_first_trace']))
    first=read(HERE/'data/so11/first-image.json.gz')
    assert direct['complete_quotient_basis']==first['complete_quotient_basis']
    assert list(map(Fraction,direct['colours']['11']['complete_first_trace']))==list(map(Fraction,first['colours']['11']['complete_first_trace']))
    assert not any(map(Fraction,direct['colours']['14']['complete_first_trace']))
    correction=read(HERE/'data/so11/finite-correction.json.gz')
    terminal=read(HERE/'data/so11/terminal-map.json.gz')
    assert correction['complete'] and terminal['complete']
    assert correction['all_homogeneous_recipe_pairings_zero']
    assert correction['lower_full_weight_relation_dimensions']==[0,0]
    assert so['whole_chain_singlet_projection']['verified']
    assert so['direct_full_first_image_verification']['verified']
    assert so['direct_full_first_image_verification']['sha256']==digest(orthogonal/'full-first-direct.json')
    value=Fraction(so['summary']['raw_third_pairing'])+Fraction(so['summary']['solved_finite_correction'])
    assert value==Fraction(so['summary']['third_differential']) and value
    for name,entry in read(HERE/'data/so11/manifest.json').items():
        compressed=(HERE/'data/so11'/(name+'.gz')).read_bytes()
        assert sha256(compressed).hexdigest()==entry['gzip_sha256']
        assert sha256(gzip.decompress(compressed)).hexdigest()==entry['uncompressed_sha256']

    required_reviews=[HERE/'SU3_INDEPENDENT_REVIEW.md',
                      sp_directory/'checks/INDEPENDENT_REVIEW.md',
                      orthogonal/'SO11_COMPLETE_CHAIN.md',
                      HERE/'INDEPENDENT_PANEL_REVIEW.md']
    assert all(path.is_file() for path in required_reviews)
    return {
        'passed':True,
        'principal_gate':'F-B03',
        'complete_panel_tasks':3,
        'input_contract':'one entry point; group, native charges, requested output, empty work directory',
        'SU3':{'classical_cohomology':su_dimension,'proper_products':su['summary']['proper_products'],
               'primitive_quotient':su['summary']['ring_generator_quotient'],
               'complete_parity_channels':parity['complete_parity_channels']},
        'Sp3':{'classical_cohomology':sp['finite_classical_cohomology_dimension'],
               'fortuitous_quotient':sp['complete_fortuitous_quotient_dimension'],
               'independent_target_coordinates':sp_independent['complete_target_integer_coordinates']},
        'SO11':{'third_differential':str(value),
                'complete_first_coordinates':direct['complete_quotient_dimension'],
                'complete_first_inverse_parents':direct['complete_inverse_parents'],
                'whole_chain_singlet_projection':True},
        'receipt_hashes':{path.name:digest(path) for path in sorted(receipts.glob('*.json')) if path.name!='complete-panel.json'},
        'independent_review_hashes':{str(path.relative_to(ROOT)):digest(path) for path in required_reviews},
        'assembly_verifier_sha256':digest(__file__),
        'scope':'Assembly and source/artifact binding only. Each task has its own complete scientific construction and independent decisive verification. No speedup, Pro-budget, new-family or d2/d4 award.'
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=HERE/'receipts/complete-panel.json')
    args=parser.parse_args()
    result=run();args.out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({key:value for key,value in result.items() if not key.endswith('hashes')},indent=2))
