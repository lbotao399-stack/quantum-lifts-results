from pathlib import Path
import subprocess,json,time,hashlib,shutil,base64,tarfile,io
ROOT=Path(__file__).resolve().parent
RUN=ROOT/'run'
receipts=[]
start=time.time()
def event(**d):
    d['elapsed']=round(time.time()-start,3);receipts.append(d)
    (ROOT/'fresh_replay_progress.json').write_text(json.dumps(receipts,indent=2)+'\n')
    print(json.dumps(d),flush=True)
raw=base64.b64decode((ROOT/'so12-j42-replay.tar.gz.b64').read_bytes())
assert hashlib.sha256(raw).hexdigest()=='fd0f6d814f0d601b25df7b80715e7e67b9d9da674b7bfa8a5e938bc636ca152d'
with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
    for member in archive:
        p=Path(member.name)
        assert (member.isfile() or member.isdir()) and not p.is_absolute() and '..' not in p.parts
    archive.extractall(ROOT,filter='data')
for line in (ROOT/'so12-j42'/'MANIFEST.sha256').read_text().splitlines():
    expected,path=line.split(None,1)
    assert hashlib.sha256((ROOT/'so12-j42'/path).read_bytes()).hexdigest()==expected
shutil.copytree(ROOT/'so12-j42',RUN,dirs_exist_ok=True)
for program in ('gram13','gram13-tail'):
    subprocess.run(['g++','-std=c++17','-O3',program+'.cpp','-o',program],cwd=RUN,check=True)
for j in range(13):
    for label,seed,program,out in (
        ('source',['python3','seed_3path_lift.py',str(j)],'gram13',RUN/'parts'/f'{j}.raw'),
        ('tail14',['python3','tail_seed_full.py','14',str(j)],'gram13-tail',RUN/'tail-full'/'14'/f'{j}.raw'),
        ('tail146',['python3','tail_seed_full.py','146',str(j)],'gram13-tail',RUN/'tail-full'/'146'/f'{j}.raw')):
        t=time.time();out.parent.mkdir(parents=True,exist_ok=True)
        definition=subprocess.check_output(seed,cwd=RUN)
        with out.open('wb') as handle:
            subprocess.run(['./'+program],cwd=RUN,input=definition,stdout=handle,check=True)
        raw=out.read_bytes()
        event(step='endpoint_partition',label=label,partition=j,seconds=round(time.time()-t,3),
              bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),
              accepted=int(raw.splitlines()[-1].split()[1]))
def command(name,args,environment=None):
    import os
    t=time.time();env=os.environ.copy();env.update(environment or {})
    with (ROOT/(name+'.log')).open('wb') as f:
        subprocess.run(args,cwd=RUN,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    event(step=name,seconds=round(time.time()-t,3),log=str(ROOT/(name+'.log')))
command('first_native',['node','grade3_run.js',*[str(RUN/'parts'/f'{j}.raw') for j in range(13)]])
command('first_native_alternate',['node','grade3_run.js',*[str(RUN/'parts'/f'{j}.raw') for j in range(13)]],{'ALT_H':'1'})
for name,i in [('tail14',14),('tail146',146)]:
    command(name,['node','tail_gamma.js',*[str(RUN/'tail-full'/str(i)/f'{j}.raw') for j in range(13)]])
    shutil.copyfile(ROOT/(name+'.log'),RUN/'tail-full'/f'{i}.json')
shutil.copyfile(ROOT/'first_native.log',RUN/'first-native-full.log')
shutil.copyfile(ROOT/'first_native_alternate.log',RUN/'first-native-full-alternate-h.log')
command('historical_zeta_receipt_check',['python3','fit_zeta.py'])
command('complete_tail_closure',['python3','closure_full.py','14','146'])
command('operator_order_controls',['node','control.js'])
from fractions import Fraction
a,b=(json.loads((ROOT/n).read_text().splitlines()[-1]) for n in ('first_native.log','first_native_alternate.log'))
assert a['gamma']==b['gamma'] and len(a['gamma'])==89
assert Fraction(int(a['zeta']),int(a['nativeCombinedScale']))==Fraction(int(b['zeta']),int(b['nativeCombinedScale']))==-33177600
assert json.loads((RUN/'native-tail-fit.json').read_text())=={'14':'374400','146':'-187200'}
for i,name in ((14,'tail14'),(146,'tail146')):
    old=json.loads((ROOT/'so12-j42'/'tail-full'/f'{i}.json').read_text())
    new=json.loads((ROOT/(name+'.log')).read_text())
    assert old==new and len(new['gamma'])==121
old=json.loads((ROOT/'so12-j42'/'first-native-full.log').read_text().splitlines()[-1])
assert old==a
result={'status':'PASS','source_partitions':13,'tail_partitions':26,'source_coordinate_count':89,
        'each_tail_coordinate_count':121,'tail_coefficients':{'14':'374400','146':'-187200'},
        'native_third_coefficient':'-33177600','alternate_homotopy_matches':True,
        'historical_outputs_exactly_reproduced':True,
        'earlier_page_status':'Historical 304-seed receipts checked, not freshly regenerated.',
        'seconds':round(time.time()-start,3)}
(ROOT/'fresh_replay_result.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result),flush=True)
