#!/usr/bin/env python3
"""Bind disjoint independent replays and certify the entire order-195 minor."""
import argparse,hashlib,json,time,resource
from pathlib import Path
import verify_suffix as suffix
HERE=Path(__file__).resolve().parent

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def rows_hash(rows):return hashlib.sha256(json.dumps(rows,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def run(prefix_path,suffix_path,out):
    start=time.process_time_ns();wall=time.monotonic_ns()
    source=suffix.REFERENCE/'extended-rank.json';data,expected_suffix_pins=suffix.validate(source)
    plan=suffix.registered.load_plan()
    expected_prefix_pins={'source_sha256':sha(source),**suffix.registered.pins(plan),'verifier_sha256':sha(suffix.REFERENCE/'verify_lower_bound_normalized.py'),'partial_verification_plan_sha256':sha(suffix.REFERENCE/'cartan-normalized-verification-plan.json')}
    old=json.loads(prefix_path.read_text());new=json.loads(suffix_path.read_text())
    assert old['pins']==expected_prefix_pins and new['pins']==expected_suffix_pins
    assert rows_hash(old['rows'])==old['completed_rows_sha256']
    assert rows_hash(new['rows'])==new['completed_rows_sha256']
    assert len(old['rows'])>=32
    assert new['passed'] and new['first_row']==32 and new['last_row_exclusive']==195 and len(new['rows'])==163
    for index,row in enumerate(old['rows']):
        assert row['index']==index and row['complete_row_identical'] and row['recipe']==data['selected_recipes'][index]
    rows=old['rows'][:32]+new['rows']
    assert len(rows)==195 and len({r['index'] for r in rows})==195
    for index,row in enumerate(rows):
        assert row['index']==index and row['recipe']==data['selected_recipes'][index]
        assert row['complete_row_identical'] and row['source_terms']==row['recipe']['source_terms'] and row['image_terms']==row['recipe']['image_terms']
        for field in ('source_polynomial_sha256','image_polynomial_sha256'):
            assert len(row[field])==64 and all(c in '0123456789abcdef' for c in row[field])
    overlaps=[]
    for index in range(32,min(len(old['rows']),195)):
        left=old['rows'][index];right=new['rows'][index-32]
        for field in ('recipe','source_terms','image_terms','source_polynomial_sha256','image_polynomial_sha256','Cartan_normal_form_terms'):assert left[field]==right[field]
        overlaps.append(index)
    columns=data['minor']['columns'];determinant=suffix.base.determinant([[row[j] for j in columns] for row in data['rows']])
    assert determinant==data['minor']['determinant']==919103
    result={'schema':'independent-Sp4-complete-joint-rank195-v1','passed':True,'rank_lower_bound':195,'map':'Complete native Q0 together with universal Cartan restriction on I12','not_Q0_only_rank':True,'prime':suffix.P,'minor':{'order':195,'columns':columns,'determinant':determinant,'method':'Independent standard-library modular Gaussian elimination'},'complete_rows':195,'full_native_source_coordinates':sum(r['source_terms'] for r in rows),'full_native_image_coordinates':sum(r['image_terms'] for r in rows),'complete_Q0_functionals':195*384,'complete_Cartan_functionals':195*16,'source_sha256':sha(source),'unchanged_prefix_receipt_sha256':sha(prefix_path),'cached_suffix_receipt_sha256':sha(suffix_path),'prefix_indices':[0,32],'suffix_indices':[32,195],'extra_reference_rows_retained':len(old['rows'])-32,'overlapping_source_and_image_digests_compared':overlaps,'all_rows_sha256':rows_hash(rows),'rows':rows,'native_pins':suffix.base.native_input.pins(),'source_code_sha256':{'aggregate.py':sha(__file__),'verify_suffix.py':sha(suffix.__file__),'native_cached.py':sha(suffix.native.__file__)},'arithmetic_controls_sha256':sha(HERE/'arithmetic-controls.json'),'cpu_ns':time.process_time_ns()-start,'wall_ns':time.monotonic_ns()-wall,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scope':'A complete rational rank lower bound from actual Pfaffian identities. It is the combined map rank, not a rank195 certificate for Q0 alone. The separate rank116 boundary certificate supplies the final finite incoming-source vanishing argument.','score_points':0}
    out.write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
    print(json.dumps({k:result[k] for k in ('passed','rank_lower_bound','full_native_source_coordinates','full_native_image_coordinates','complete_Q0_functionals','complete_Cartan_functionals')}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--prefix',type=Path,default=HERE/'reference-prefix.json');p.add_argument('--suffix',type=Path,default=HERE/'suffix-review.json');p.add_argument('--out',type=Path,default=HERE/'complete-rank195.json');a=p.parse_args()
    run(a.prefix,a.suffix,a.out)
