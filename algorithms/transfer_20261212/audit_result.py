"""Post-trial arithmetic checks. All scientific inputs here come from the frozen trials."""
from pathlib import Path
from fractions import Fraction
from contextlib import redirect_stdout
import io,json
import verify_archive as archive

def check():
    p=archive.p
    with redirect_stdout(io.StringIO()) as stream:
        archive.audit()
    quick=archive.read(p/'receipt.json')
    assert quick==json.loads(stream.getvalue())
    logs=archive.read(p/'INTERACTIONS.json')['commands_and_outputs']
    assert [(e['idx'],e['stage']) for e in logs] == (
        [(i,s) for s in ('start','disclosure','copy') for i in range(3)] +
        [(i,s) for i in range(3) for s in ('generation','review','finish')])
    assert all(e['exit_code']==0 for e in logs)
    dirs=[p/'trials'/str(i) for i in range(3)]
    data=[archive.read(d/'TRIAL.json') for d in dirs]
    cpu=quick['cpu_upper_seconds']
    for e in logs:
        idx=e['idx']
        if e['stage']=='copy':
            assert e['stdout']==(p/f'TASK-{idx}.json').read_text()
            assert 'ulimit -t 1' in e['cmd'] and 'taskset -c 0 cat ' in e['cmd']
            cpu+=1
        elif e['stage']=='finish':
            out=json.loads(e['stdout'])
            assert all(v==data[idx][k] for k,v in out.items())
    assert cpu<=14400
    intervals=[]
    disk=0
    for folder,t in zip(dirs,data):
        intervals.extend((r['monotonic_started_ns'],r['monotonic_started_ns']+r['wall_ns']) for r in t['stages'])
        disk+=max([sum(f.stat().st_size for f in folder.rglob('*') if f.is_file())]+[s['aggregate_disk_high_water_bytes'] for s in t['stages']])
    intervals.sort()
    assert all(x[1]<=y[0] for x,y in zip(intervals,intervals[1:]))
    assert disk<=10737418240
    cert=[archive.read(d/'artifacts/generation/certificate.json') for d in dirs]
    # Evaluate both inverse columns for the two native tests at each rank.
    for c in cert[:2]:
        (a,b),(d,e)=[[Fraction(x) for x in row] for row in c['pairing_matrix']]
        assert a*e-b*d==Fraction(c['determinant'])!=0
        for i,v in enumerate(cert[:2]):
            u,w=map(Fraction,v['source']['inverse_column'])
            assert (a*u+b*w,d*u+e*w)==(1-i,i)
        assert [v['induced_rank'] for v in c['outgoing']]==[0]*7
    s=cert[2]
    full,space,terminal=[x[0] for x in s['dimensions']]
    parent=s['parent']
    assert parent['full_differential']['rank']==terminal
    assert sum(x['rank'] for x in s['incoming_bounds'])==full
    lower_bound=int(parent['value']!=0)
    upper_bound=space-parent['source_minor']['rank']-parent['augmented_lower']['rank']
    assert lower_bound==upper_bound==1
    return dict(passed=True,stage_count=len(intervals),no_overlap=True,
                cpu_upper_including_disclosure_copies=cpu,workspace_bytes_with_final_receipts=disk,
                both_joint_pairings='identity',symplectic_highest_multiplicity=upper_bound)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    print(json.dumps(check(),indent=2))
