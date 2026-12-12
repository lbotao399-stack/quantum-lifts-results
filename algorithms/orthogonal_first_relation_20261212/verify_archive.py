"""Authenticate an archived trial and reproduce all deterministic scientific bytes."""
from pathlib import Path
import hashlib, json, sys, subprocess, tempfile
p=Path(__file__).resolve().parent
trial=p/'trial'
def read(f):return json.loads(f.read_bytes())
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
log=read(p/'INTERACTIONS.json')
j=read(trial/'TRIAL.json')
old=Path(next(iter(j['artifact_files']))).parents[2]
assert j['generic_commit']==log['generic_commit']
assert j['resource_compliant'] and j['source_files_unchanged'] and j['artifacts_unchanged']
assert j['status']=='finished' and j['source_manifest_sha256']==sha(p/'SOURCE.json')
assert j['elapsed_wall_ns']<=3600000000000 and j['cpu_seconds_charged_upper_bound']<=14400
assert len(j['affinity_cores'])<=4 and j['workspace_bytes']<=10737418240
assert j['limits']['controller_memory_bytes']+j['limits']['worker_memory_bytes']<=17179869184
for name,digest in read(p/'SOURCE.json')['sources'].items():
    assert sha(p.parents[1]/name)==digest
for path,digest in j['artifact_files'].items():
    assert sha(trial/Path(path).relative_to(old))==digest
assert [r['stage'] for r in j['stages']]==['disclosure','generation','review']
for r in j['stages']:
    a=trial/'stages'/r['identifier']
    assert read(a/'run_receipt.json')==r and r['accepted'] and r['exit_code']==0
    assert not r['violation'] and not r['policy_blocks']
    assert (a/'policy.jsonl').stat().st_size==0
    assert r['aggregate_RSS_peak_upper_bound_bytes']<=17179869184
task=trial/'artifacts'/'disclosure'/'TASK.json'
assert task.read_bytes()==(p/'TASK.json').read_bytes()
with tempfile.TemporaryDirectory() as d:
    out=Path(d)
    subprocess.run([sys.executable,'-B',p/'generate.py',task,out],check=True,stdout=subprocess.DEVNULL)
    for f in out.iterdir():assert sha(f)==sha(trial/'artifacts'/'generation'/f.name)
    subprocess.run([sys.executable,'-B',p/'review.py',task,out,out/'review.json'],check=True,stdout=subprocess.DEVNULL)
    assert sha(out/'review.json')==sha(trial/'artifacts'/'review'/'result.json')
print('All stages and deterministic scientific artifacts passed.')
