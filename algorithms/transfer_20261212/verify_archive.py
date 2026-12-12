"""Verify exact receipts across the whole batch and optionally reproduce the scientific outputs."""
import argparse,hashlib,json,sys,tempfile,subprocess
from pathlib import Path
p=Path(__file__).resolve().parent
def read(path):return json.loads(path.read_bytes())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def audit(replay=False):
    generic=read(p/'SOURCE.json')
    for file,dig in generic['sources'].items():
        if file.endswith('/libpaths.so') and not replay:continue
        assert sha(p.parents[1]/file)==dig
    clocks=[];cpu=disk=peak=0
    log=read(p/'INTERACTIONS.json')
    for slot in range(3):
        q=p/'trials'/str(slot)
        w=read(q/'TRIAL.json');clocks.append(w)
        original=Path(next(iter(w['artifact_files']))).parents[2]
        assert w['generic_commit']==log['generic_commit'] and w['source_manifest_sha256']==sha(p/'SOURCE.json')
        assert w['resource_compliant'] and w['artifacts_unchanged'] and w['source_files_unchanged'] and w['status']=='finished'
        assert len(w['affinity_cores'])<=4 and w['affinity_cores']==clocks[0]['affinity_cores']
        assert w['limits']['controller_memory_bytes']+w['limits']['worker_memory_bytes']<=17179869184
        assert w['elapsed_wall_ns']<=3600000000000
        cpu+=w['cpu_seconds_charged_upper_bound'];disk+=w['workspace_bytes']
        assert [s['stage'] for s in w['stages']]==['disclosure','generation','review']
        for s in w['stages']:
            d=q/'stages'/s['identifier']
            assert read(d/'run_receipt.json')==s
            assert not s['policy_blocks'] and not s['violation'] and s['accepted'] and s['exit_code']==0
            assert not (d/'policy.jsonl').read_bytes()
            peak=max(peak,s['aggregate_RSS_peak_upper_bound_bytes'])
        for path,dig in w['artifact_files'].items():
            assert sha(q/Path(path).relative_to(original))==dig
        task=q/'artifacts/disclosure/TASK.json'
        assert task.read_bytes()==(p/f'TASK-{slot}.json').read_bytes() and read(task)['slot']==slot
        review=q/'artifacts/review/review.json'
        assert read(review)['passed']
        if replay:
            with tempfile.TemporaryDirectory() as temp:
                cert=Path(temp)/'certificate.json'
                subprocess.run([sys.executable,'-B',p/'stage.py','generate',temp,task],check=True)
                assert sha(cert)==sha(q/'artifacts/generation/certificate.json')
                subprocess.run([sys.executable,'-B',p/'stage.py','review',temp,task,cert],check=True)
                assert sha(Path(temp)/'review.json')==sha(review)
    t=max(w['started_monotonic_ns']+w['elapsed_wall_ns'] for w in clocks)-min(w['started_monotonic_ns'] for w in clocks)
    assert max(w['started_monotonic_ns'] for w in clocks)<min(w['task_disclosed_monotonic_ns'] for w in clocks)
    assert max(w['stages'][0]['monotonic_started_ns'] for w in clocks)<min(w['stages'][1]['monotonic_started_ns'] for w in clocks)
    assert cpu<=14400 and peak<=17179869184 and disk<=10737418240 and t<=3600000000000
    print(json.dumps(dict(passed=True,all_three_elapsed_ns=t,cpu_upper_seconds=cpu,
                disk_combined_bytes=disk,peak_upper_bytes=peak,science_replayed=replay),indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--replay',action='store_true')
    audit(ap.parse_args().replay)
