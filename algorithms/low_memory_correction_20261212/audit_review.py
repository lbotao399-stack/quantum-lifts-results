"""Check the additional all-coordinate audit independently from the trial."""
from review import *

def audit(raw):
    costs=resources(raw)
    source=json.loads(Path('data/N4_SU3_j30_independent_residuals_20261118.json').read_bytes())
    historical=read_blob('algorithms/su3_coupled_rank_20261205/data/native-stages/discovered-50.json.gz')
    expected=['suffix_script','suffix_compile','suffix_link','audit_plan']
    rows={x['label']:x for x in raw['calls']}
    matrices=0
    entries=0
    checks=0
    for i,t in enumerate(historical["stages"]):
        o,k=t['order'],t['target']
        count=t['evaluations']
        a=next(r for r in source['targets'] if r['equation']==o and r['target']==k)
        for start in range(t['rank_increment'],count,2000):
            label=f"suffix{i}-{start}"
            expected.append(label)
            assert rows[label]['argv']==['./suffix',f'work/{o}-{k}',str(start),str(min(2000,count-start))]
        label='audit'+str(i)
        expected.append(label)
        r=json.loads(rows[label]['log'])
        assert r["rhs"]==a['rhs_sha256']
        assert r["stage"]==i and r["coordinates"]==count and r['selected_rows']==t['rank_increment']
        assert r["all_hashes"]==[m[-1] for m in a['matrices']]
        assert r["matrices"]==len(r['all_hashes'])
        assert r["entries"]==a['matrix_entries'] and r["zero_residuals"]==3*count
        matrices+=r['matrices'];entries+=r['entries'];checks+=r['zero_residuals']
    assert [r["label"] for r in raw["calls"]]==expected
    assert entries==1739328032 and matrices==378 and checks==300921
    original=read_blob("summary.json")
    peak=max(original["accepted"]["peak_bound_bytes"],costs["peak_bound_bytes"])
    charge=original["cpu_charge_including_rejected_ns"]+costs["charged_ns"]+120*10**9
    assert 10*peak<=original["historical"]["rss_lower_bytes"]
    assert charge<=int(Decimal(original["historical"]["cpu"])*10**9)
    return dict(costs=costs,matrices=matrices,entries=entries,signed_rhs=50,zero_residuals=checks,
                combined_charge_ns=charge,combined_peak_bound_bytes=peak)
if __name__=='__main__':
    name='audit.json.gz.b64'
    if sys.argv[1:]==['--capture']:write_blob(name,capture('audit/costs'))
    data=capture('audit/costs') if sys.argv[1:]==['--replay'] else read_blob(name)
    checked=audit(data)
    if len(sys.argv)==1:assert checked==read_blob("audit-summary.json")
    print(json.dumps(checked,sort_keys=True,indent=2))
