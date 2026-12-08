#!/usr/bin/env python3
"""Authenticate disjoint independent native replays and certify joint rank195."""
import argparse,hashlib,json,time,resource
from pathlib import Path
import verify_suffix as shared
HERE=Path(__file__).resolve().parent

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def row_hash(rows):return hashlib.sha256(json.dumps(rows,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def verify_rows(receipt,data,first,last):
    assert row_hash(receipt['rows'])==receipt['completed_rows_sha256']
    assert len(receipt['rows'])==last-first
    for index,row in enumerate(receipt['rows'],first):
        assert row['index']==index and row['recipe']==data['selected_recipes'][index] and row['complete_row_identical']
        assert row['source_terms']==row['recipe']['source_terms'] and row['image_terms']==row['recipe']['image_terms']
        for field in ('source_polynomial_sha256','image_polynomial_sha256'):
            assert len(row[field])==64 and all(c in '0123456789abcdef' for c in row[field])

def run(out):
    started=time.process_time_ns();wall=time.monotonic_ns()
    source=shared.REFERENCE/'extended-rank.json';data,native_pins=shared.validate(source)
    plan_path=HERE/'PARALLEL_PLAN.json';plan=json.loads(plan_path.read_text());assert sha(source)==plan['source_sha256']
    assert plan['aggregate_sha256']==sha(__file__) and plan['range_verifier_sha256']==sha(HERE/'verify_range.py')
    oldplan=shared.registered.load_plan()
    expected_reference={'source_sha256':sha(source),**shared.registered.pins(oldplan),'verifier_sha256':sha(shared.REFERENCE/'verify_lower_bound_normalized.py'),'partial_verification_plan_sha256':sha(shared.REFERENCE/'cartan-normalized-verification-plan.json')}
    prefix=json.loads((HERE/'reference-prefix.json').read_text());assert sha(HERE/'reference-prefix.json')==plan['unchanged_reference_sha256'] and prefix['pins']==expected_reference
    verify_rows(prefix,data,0,len(prefix['rows']));assert len(prefix['rows'])>=32
    serial=json.loads((HERE/'suffix-review.json').read_text());assert sha(HERE/'suffix-review.json')==plan['serial_suffix_sha256'] and serial['pins']==native_pins
    verify_rows(serial,data,32,42)
    rows=prefix['rows'][:32]+serial['rows'];overlaps=[]
    for index in range(32,min(len(prefix['rows']),42)):
        left=prefix['rows'][index];right=serial['rows'][index-32]
        for field in ('recipe','source_terms','image_terms','source_polynomial_sha256','image_polynomial_sha256','Cartan_normal_form_terms'):assert left[field]==right[field]
        overlaps.append(index)
    range_receipts=[];next_index=42
    for entry in plan['ranges']:
        first,last=entry['first_row'],entry['last_row_exclusive'];assert first==next_index and first<last<=195
        path=HERE/entry['output'];receipt=json.loads(path.read_text())
        assert receipt['range_id']==entry['id'] and receipt['passed']
        assert receipt['first_row']==first and receipt['last_row_exclusive']==last
        expected={'native_workflow':native_pins,'parallel_plan_sha256':sha(plan_path),'range_verifier_sha256':sha(HERE/'verify_range.py'),'range':[first,last]}
        assert receipt['pins']==expected;verify_rows(receipt,data,first,last)
        rows.extend(receipt['rows']);next_index=last
        range_receipts.append({'id':entry['id'],'indices':[first,last],'path':entry['output'],'sha256':sha(path),'runs':receipt['runs']})
    assert next_index==195 and len(rows)==195 and [r['index'] for r in rows]==list(range(195))
    cols=data['minor']['columns'];assert len(cols)==len(set(cols))==195
    determinant=shared.base.determinant([[row[j] for j in cols] for row in data['rows']]);assert determinant==data['minor']['determinant']==919103
    result={'schema':'independent-Sp4-complete-joint-rank195-partitioned-v1','passed':True,'rank_lower_bound':195,'map':'Full native Q0 plus universal Cartan restriction on I12','not_Q0_only_rank':True,'prime':shared.P,'minor':{'order':195,'columns':cols,'determinant':determinant,'method':'Independent standard-library modular Gaussian elimination'},'complete_rows':195,'full_native_source_coordinates':sum(r['source_terms'] for r in rows),'full_native_image_coordinates':sum(r['image_terms'] for r in rows),'full_Q0_functionals_checked':195*384,'literal_Cartan_functionals_checked':195*16,'source_sha256':sha(source),'parallel_plan_sha256':sha(plan_path),'aggregate_sha256':sha(__file__),'unchanged_reference_receipt_sha256':sha(HERE/'reference-prefix.json'),'serial_suffix_receipt_sha256':sha(HERE/'suffix-review.json'),'reference_indices_used':[0,32],'serial_indices_used':[32,42],'range_receipts':range_receipts,'overlapping_complete_source_and_image_digests_checked':overlaps,'all_rows_sha256':row_hash(rows),'rows':rows,'native_pins':shared.base.native_input.pins(),'range_CPU_ns':sum(run['cpu_ns'] for receipt in range_receipts for run in receipt['runs']),'prefix_and_serial_final_CPU_available':False,'resource_scope':'The two intentionally interrupted preliminary runs retain their last logged CPU/RSS and all rows. Every completed range stage records exact process CPU and RSS; no complete elapsed-time or totalCPU benchmark is claimed.','cpu_ns':time.process_time_ns()-started,'wall_ns':time.monotonic_ns()-wall,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scope':'The nonzero minor proves a rational rank lower bound for the combined map. It is not a Q0-only rank or H12(I)=0 claim. Together with the separately accepted boundary rank116 and complete dimension311, it gives the finite incoming-source vanishing criterion.','score_points':0}
    out.write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
    print(json.dumps({key:result[key] for key in ('passed','rank_lower_bound','full_native_source_coordinates','full_native_image_coordinates','full_Q0_functionals_checked','literal_Cartan_functionals_checked','range_CPU_ns')}),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,default=HERE/'complete-rank195.json');args=parser.parse_args();run(args.out)
