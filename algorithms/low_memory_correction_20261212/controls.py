"""Independent checks on historical CPU, memory and scientific receipts."""
from pathlib import Path
from decimal import Decimal
from statistics import median
import re,gzip,hashlib,json,zipfile

def sha(x):return hashlib.sha256(x).hexdigest()
def historical():
    cost=Path("algorithms/su3_coupled_rank_20261205/data/native-stages/full-costs.json.gz")
    d=json.loads(gzip.decompress(cost.read_bytes()))
    orig=Path("data/N4_SU3_j30_independent_residuals_20261118.json")
    assert sha(orig.read_bytes())==d["original_receipt_sha256"]
    refs=json.loads(orig.read_bytes())
    maps={tuple(row["target"]):row["matrices"] for row in d["native_targets"]}
    assert len(maps)==len(refs["targets"])==50
    for target in refs["targets"]:
        assert maps[target["equation"],target["target"]]==[row[:2]+row[3:] for row in target["matrices"]]
        assert target["joint_residual_nonzero"]==0
    assert sum(map(len,maps.values()))==378
    assert sum(a*b for grp in maps.values() for _,_,a,b,_ in grp)==1739328032
    assert len(d["runs"])==123
    cpu=Decimal(0)
    memory=0
    for record in d["runs"]:
        raw=record["time_lp"]
        assert sha(raw.encode())==record["time_sha256"]
        cpu+=sum(Decimal(re.search("^"+key+r"\s+([\d.]+)",raw,re.M)[1]) for key in ("user","sys"))
        peak=int(re.search(r"(\d+)\s+maximum resident set size",raw)[1])
        if peak>memory:
            memory=peak
            program=record['name']
    assert cpu==Decimal(d["costs"]["charged_cpu_seconds"])==Decimal("122733.06")
    assert memory==d["costs"]["largest_process_rss_bytes"]==7782006784
    return dict(sha256=sha(cost.read_bytes()),cpu=str(cpu),rss_lower_bytes=memory,peak_invocation=program,
                phases=d['costs']['cpu_seconds_by_phase'],platform=d['platform'],runs=123)

def exceptional():
    path=Path("algorithms/bmn_level_census_20261205/data/")
    files=[path/f"two-impurity-{k}.json" for k in ("trials","review")]
    t,a=(json.loads(f.read_bytes()) for f in files)
    assert len(t['trials'])==a["fresh_processes"]==40 and not t["pilot"]
    g=a['groups']['G2'];assert g['columns']==12
    archive=path/'two-impurity-certificates.zip'
    with zipfile.ZipFile(archive) as z:
        raw={k:z.read('G2/'+k+'.json') for k in ('answer','native','reference')}
    assert {k:sha(v) for k,v in raw.items()}==g['sha256']
    ans=json.loads(raw['answer'])['rows']
    ref=json.loads(raw['reference'])['certificates']
    native=json.loads(raw['native'])
    assert native['prime']==1000003
    assert [(r['level'],r['b']) for r in ans]==[(l,b) for l in (18,22,26,30) for b in (0,1,2)]
    def minor(a,r,key,rank='rank',cols='columns'):
        assert a[rank]==r==len(set(a[cols]))==len(a[key]) and a['determinant']%1000003
    for i,(answer,n) in enumerate(zip(ans,native['certificates'],strict=True)):
        b=answer['b']
        outgoing=answer['outgoing']+[0]
        for k in range(b+1):
            h=answer['cochains'][k]-outgoing[k]-outgoing[k+1]
            assert h==answer['cohomology'][k]==answer['proper'][k] and not answer['fortuitous'][k]
            assert answer['highest'][k]==h-(ans[i-1]['cohomology'][k] if k<b else 0)
        if b:minor(n['products'],answer['proper'][1],'witnesses')
        if b==2:
            minor(n['boundary'],outgoing[2],'sources')
            minor(ref[i//3]['images'][0]['image'],outgoing[2],'witnesses',cols='evaluation_columns')
        for item in ref[i//3]['products']['blocks']:
            if item['b']==b:
                minor(item,answer['proper'][item['spin']],'witnesses','proper_rank','evaluation_columns')
    trials={}
    for row in t['trials']:
        if row["group"]!="G2":continue
        impl=row['implementation']
        assert row['exit']==0 and row['cpu_us']==row['user_us']+row['system_us']
        assert row['answer_sha256']==g['sha256']['answer']
        assert row['certificate_sha256']==g['sha256']['reference' if impl=='direct' else 'native']
        trials.setdefault(impl,[]).append(row)
    for impl in trials:
        assert sorted(r['pair'] for r in trials[impl])==list(range(1,6))
    for old,new in (('direct','native'),('python-check','native-control')):
        c=median(r['cpu_us'] for r in trials[old])
        d=median(r['cpu_us'] for r in trials[new])
        u=min(r['peak_rss_bytes'] for r in trials[old])
        v=max(r['peak_rss_bytes'] for r in trials[new])
        assert d<=c and 10*v<=u
        assert dict(reference_median_cpu_us=c,new_median_cpu_us=d,reference_min_peak_bytes=u,
                    new_max_peak_bytes=v,passed=True)==g["comparisons"][old]==t["comparisons"]["G2"][old]
    return dict(sha256={f.name:sha(f.read_bytes()) for f in [*files,archive]},G2=g)

if __name__=='__main__':
    print(json.dumps(dict(SU3=historical(),G2=exceptional()),sort_keys=True))
