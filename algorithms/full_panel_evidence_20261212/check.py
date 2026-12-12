"""Authenticate all complete receipts, postconditions and integer comparisons."""
from __future__ import annotations
import argparse
import base64
from collections import defaultdict
from fractions import Fraction
import hashlib
import importlib.util
import io
import json
import lzma
from pathlib import Path
from statistics import median
import tarfile
import tempfile

HERE=Path(__file__).resolve().parent
PANEL=HERE.parent/'full_panel_timing_20261212'
SUPPLEMENT=HERE.parent/'structural_lock_20261212'
JETS=HERE.parent/'jet_minors_20261212'
QUICK=HERE.parent/'quick_orthogonal_20261212'
PACKED=HERE.parent/'packed_orthogonal_20261212'
def sha(data):
    return hashlib.sha256(data).hexdigest()
def read(p):
    return json.loads(p.read_bytes())
def digest(p):
    return sha(p.read_bytes())
def extract(dest):
    idx=read(HERE/'index.json')
    data=bytearray()
    for i,(length,expected) in enumerate(idx['parts']):
        b=(HERE/f'part{i:03}.xz.b64').read_bytes()
        assert len(b)==length and sha(b)==expected
        data.extend(b)
    compressed=base64.b64decode(b''.join(bytes(data).split()),validate=True)
    assert len(compressed)==idx['bytes'] and sha(compressed)==idx['sha256']
    payload=lzma.decompress(compressed)
    assert sha(payload)==idx['archive_sha256']
    dest.mkdir(parents=True,exist_ok=False)
    found=set()
    with tarfile.open(fileobj=io.BytesIO(payload),mode='r:') as archive:
        for item in archive:
            p=Path(item.name)
            assert item.isfile() and not p.is_absolute() and '..' not in p.parts and p not in found
            found.add(p)
            out=dest/p
            out.parent.mkdir(parents=True,exist_ok=True)
            out.write_bytes(archive.extractfile(item).read())
    assert len(found)==idx['files']
def lock(folder):
    registration=read(folder/'PANEL.json')
    assert (folder/'measure.py').read_bytes()==(PANEL/'measure.py').read_bytes()
    assert (folder/'bootstrap.py').read_bytes()==(PANEL/'bootstrap.py').read_bytes()
    for name,value in registration['input_hashes'].items():
        assert digest(folder/name)==value
    return {'PANEL.json':digest(folder/'PANEL.json'),**registration['input_hashes']}
def checker():
    spec=importlib.util.spec_from_file_location('clock_release',PANEL/'measure.py')
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def summary(root,quick=QUICK,packed=PACKED):
    locks={f:lock(f) for f in (PANEL,SUPPLEMENT)}
    one=read(PANEL/'PANEL.json')
    two=read(SUPPLEMENT/'PANEL.json')
    two['input_hashes']=one['input_hashes']
    assert two==one
    a,b=[read(f/'sources.json') for f in (PANEL,SUPPLEMENT)]
    proof=b['code_sha256'].pop('algorithms/structural_reduction_20261204/SFT_STRAIGHTENING.md')
    assert a==b and len(proof)==64
    for folder in (JETS,JETS/'su_acceleration'):
        for line in (folder/'source.sha256').read_text().splitlines():
            h,n=line.split()
            assert digest(folder/n)==h
    for line in (quick/'evidence'/'build.sha256').read_text().splitlines():
        h,n=line.split()
        if not n.endswith('.so'):
            assert digest(quick/n)==h
    for line in (packed/'build.sha256').read_text().splitlines():
        h,n=line.split()
        if not n.endswith('.so'):
            assert digest(packed/n)==h
    spec=importlib.util.spec_from_file_location('jet_packets',JETS/'evidence'/'unpack.py')
    packets=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(packets)
    jet_certificates={}
    for key in ('SU3','Sp3'):
        data=packets.unpack(key)
        packets.validate(key,data)
        if key=='SU3':
            channels=[]
            for line in data.splitlines():
                if line.startswith(b'factor '):
                    n,f,a,b,t=map(int,line.split()[1:6])
                    channels.append([[n,f,a,b,t],[7-n,3-f,4-b,4-a,-t]])
            assert channels==one['tasks']['SU3']['raw_before_empty_filter']
        jet_certificates[key]=sha(data)
    mod=checker()
    records=defaultdict(lambda:defaultdict(list))
    affinities=defaultdict(list)
    codes={'A':('SO11','structural'),'B':('SU3','reusable'),'C':('SO11','reusable'),
           'D':('SO11','native'),'E':('Sp3','reusable'),'F':('Sp3','native'),'G':('SU3','native'),
           'Q':('SO11','candidate'),'R':('SO11','candidate'),'S':('Sp3','candidate'),'U':('SU3','candidate')}
    identities={}
    certs={}
    rows={}
    earlier={}
    names=set()
    for code,(group,engine) in codes.items():
        for rep in range(1,4):
            name=code+str(rep)+('proof' if code=='A' else '')
            names.add(name)
            folder=root/name
            r=read(folder/'receipt.json')
            assert (group,engine,rep)==(r['group'],r['engine'],r['replicate'])
            assert r['sha256']==locks[SUPPLEMENT if code in ('A','R') else PANEL]
            assert r['status']=='passed' and r['exit_code']==0
            assert r['cpu_ns']==r['user_ns']+r['system_ns']>0 and r['wall_ns']>0
            assert r['log_sha256']==digest(folder/'execution.log')
            assert len(r['affinity'])==1 and r['sample_count']>0
            assert 0<r['largest_individual_sample_bytes']<=r['rss_sample_peak_bytes']
            assert r['rss_sample_peak_bytes']==sum(p[1] for p in r['concurrent_at_peak'])
            assert r['wait4_hwm_bytes']>0
            affinities[r['affinity'][0]].append((r['unix_ns'],r['unix_ns']+r['wall_ns'],name))
            result=mod.summarize(engine,group,folder/'work')
            assert result['answer']==r['answer'] and result['stages']==r['stages']
            if engine=='structural':
                review=read(folder/'work'/'independent-verification.json')
                assert review['SFT_straightening_proof_sha256']==proof
                tests=read(folder/'work'/'mutation-checks.json')
                assert tests['passed'] and len(tests['records'])==7
                assert all(t['rejected'] for t in tests['records'])
            if engine=='reusable' and group=='SO11':
                review=read(folder/'work'/'task-receipt.json')
                assert review['summary']['first_target_direct_inverse_parents']==181596
            hashes=read(folder/'inventory.json')
            assert sha(json.dumps(hashes,sort_keys=True).encode())==r['artifacts_digest']
            included=mod.inventory(folder/'work')
            assert all(hashes[k]==v for k,v in included.items())
            if engine=='candidate':
                label='SO11-early' if code=='Q' else group
                assert identities.setdefault(label,r['candidate_sha256'])==r['candidate_sha256']
                assert len(r['concurrent_at_peak'])==1
                if group=='SO11':
                    folder_code=packed if code=='R' else quick
                    assert digest(folder_code/'solve.py')==r['candidate_sha256']
                    for file in ['orbits.txt','certificate.json']:
                        included[file]=digest(quick/'evidence'/file)
                else:
                    included['certificate.txt']=jet_certificates[group]
                    assert read(folder/'work'/'result.json')['independent_decisive_check']
                assert included==hashes
                manifest={k:v for k,v in included.items() if k!='result.json'}
                assert certs.setdefault(group,manifest)==manifest
            if code!='Q':records[group][engine].append(r)
            target=earlier if code=='Q' else rows
            target[name]={k:r[k] for k in ('group','engine','replicate','cpu_ns','wall_ns',
                 'largest_individual_sample_bytes','rss_sample_peak_bytes','wait4_hwm_bytes',
                 'work_final_bytes','disk_peak_observed_bytes','affinity','answer')}
    for n in ('A1','A2'):
        f=root/n
        r=read(f/'receipt.json')
        assert r['status']=='failed' and r['sha256']==locks[PANEL]
        out=(f/'execution.log').read_bytes()
        assert b'FileNotFoundError' in out and b'SFT_STRAIGHTENING.md' in out and sha(out)==r['log_sha256']
    assert (root/'A3/CANCELLED.txt').is_file()
    assert {p.parent.name for p in root.glob('*/receipt.json')}==names|{'A1','A2'}
    for intervals in affinities.values():
        intervals.sort()
        for x,y in zip(intervals,intervals[1:]):
            assert x[1]<=y[0],(x,y)
    groups={}
    for g,jobs in records.items():
        assert set(jobs)==set(one['tasks'][g]['reference_implementations'])|{'candidate'}
        med={k:median(v['cpu_ns'] for v in rows) for k,rows in jobs.items()}
        opt=med.pop('candidate')
        fastest=min(med.values())
        baseline=min(v['largest_individual_sample_bytes'] for k in med for v in jobs[k])
        peak=max(v['wait4_hwm_bytes'] for v in jobs['candidate'])
        tests={k:opt*one[k]['cpu_factor']<=fastest and peak*one[k]['peak_factor']<=baseline
               for k in ('b04','b05')}
        groups[g]=dict(reference_median_cpu_ns=med,fastest_median_cpu_ns=fastest,
                      candidate_median_cpu_ns=opt,reference_peak_lower_bytes=baseline,
                      candidate_peak_upper_bytes=peak,cpu_factor=str(Fraction(fastest,opt)),
                      memory_factor_lower=str(Fraction(baseline,peak)),**tests)
    # The earlier SO11 implementation is disclosed as a separate candidate.
    # Its largest RSS does not meet the stronger individual-observation screen.
    old_median=median(v['cpu_ns'] for v in earlier.values())
    old_peak=max(v['wait4_hwm_bytes'] for v in earlier.values())
    preliminary=dict(rows=earlier,candidate_median_cpu_ns=old_median,candidate_peak_upper_bytes=old_peak,
                     b05_individual_screen=(10*old_peak<=groups['SO11']['reference_peak_lower_bytes']
                                            and 100*old_median<=groups['SO11']['fastest_median_cpu_ns']))
    return dict(schema='full-panel-measured-1',pin=one['pin'],groups=groups,rows=rows,early_so11=preliminary,
                candidate_executable_sha256=identities,certificate_sha256=certs,
                b04=all(v['b04'] for v in groups.values()),b05=all(v['b05'] for v in groups.values()))
def verify(dest):
    extract(dest)
    outcome=summary(dest)
    assert outcome==read(HERE/'results.json')
    print(json.dumps({k:v for k,v in outcome.items() if k!='rows'},indent=1))
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required.')
    parser=argparse.ArgumentParser()
    parser.add_argument('--extract',type=Path)
    args=parser.parse_args()
    if args.extract:
        verify(args.extract)
    else:
        with tempfile.TemporaryDirectory() as temp:
            verify(Path(temp)/'evidence')
