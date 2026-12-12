"""Whole cold-run process-tree accountant. The stopwatch surrounds the full driver."""
from __future__ import annotations
import argparse,hashlib,json,os,subprocess,sys,time,traceback
from pathlib import Path
from fractions import Fraction

HERE=Path(__file__).resolve().parent
def hashfile(p):
    h=hashlib.sha256()
    with p.open('rb') as fp:
        for b in iter(lambda:fp.read(131072),b''):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(p.read_bytes())
def inventory(p):return {str(f.relative_to(p)):hashfile(f) for f in sorted(p.rglob('*')) if f.is_file()}

def check_sources(s):
    manifest=read(HERE/'sources.json')
    assert inventory(s)=={**manifest['code_sha256'],**manifest['adapted']},'Source checkout changed'

def command(sealed,group,engine,w,candidate=None):
    a=sealed/'algorithms'
    python=[sys.executable,'-B','-u']
    t=next(t for t in read(a/'native_solver_20261204/TASKS.json')['tasks'] if t['group']==group)
    if engine=='native':
        return python+[str(a/'native_solver_20261204/solver.py'),'--group',group,
            '--charges',json.dumps(t['charges']),'--output',t['requested_output'],'--workdir',str(w),
            '--workers','1','--mode','optimized']
    if engine=='reusable':
        c=t['charges']
        if group=='SO11':c=c['target']
        output=dict(SO11='third_differential',SU3='primitive_generator',Sp3='fortuitous_quotient')[group]
        return python+[str(a/'reusable_solver_20261204/solve.py'),'--group',group,
            '--charges',json.dumps(c['dotted']+c['theta']),'--output',output,'--work',str(w),'--sources',str(sealed)]
    if engine=='structural':
        assert group=='SO11'
        return python+[str(a/'structural_reduction_20261204/run.py'),'--power','6','--work',str(w),
                '--implementation-registration',str(a/'structural_reduction_20261204/IMPLEMENTATION_SEAL_20261204.json')]
    assert engine=='candidate' and candidate
    return (python if candidate.suffix=='.py' else [])+[str(candidate),'--sources',str(a/'dual_singlets_20261118'),'--out',str(w)]

def simultaneous(pid):
    # No PID re-use of session leader until the supervisor calls wait4.
    data=[]
    for name in os.listdir('/proc'):
        if not name.isdecimal():continue
        try:
            row=Path('/proc',name,'stat').read_text().rsplit(')',1)[1].split()
            if int(row[3])==pid: data.append([int(name),int(row[21])*os.sysconf('SC_PAGE_SIZE')])
        except (OSError,IndexError,ValueError):pass
    return data

def sample_disk(folder):
    n=0
    for root,_,files in os.walk(folder):
        for name in files:
            try:n+=os.stat(os.path.join(root,name)).st_size
            except OSError:pass
    return n

def summarize(engine,group,w):
    def get(name):return read(w/name)
    if engine=='candidate':
        result=get('result.json')
        assert result['passed'] and result['stages']
        stages=result['stages']
    elif engine=='reusable':
        if group=='Sp3':
            result=get('result.json')
            assert result['passed'] and get('independent_receipt.json')['passed']
            assert get('execution_receipt.json')['passed']
            stages=[dict(build_wall_ns=result['build_wall_ns'],extract_wall_ns=result['extraction_wall_ns'],
                         with_verification_ns=get('execution_receipt.json')['wall_ns'])]
        else:
            packet=get('task-receipt.json')
            assert packet['passed']
            result,stages=packet['summary'],packet['stages']
    elif engine=='native':
        assert get('RUN.json')['passed']
        if group=='SO11':
            result=get('native/RECEIPT.json')
            assert result['status']=='passed' and result['independent_decisive_review']=='passed'
            stages=result['stages']
        else:
            r=get('native/complete_run.json')
            assert r['passed']
            if group=='Sp3':
                result=get('native/finite_certificate.json')
                stages=get('native/receipt.json')['stages']+[dict(with_verification_ns=r['wall_ns'])]
            else:result,stages=r['summary'],r['stages']
    else:
        r=get('execution.json')
        assert r['status']=='passed' and r['independent_verification'] and r['targeted_corruptions_rejected']==7
        result=get('certificate.json')
        stages=result['stages']+get('independent-verification.json')['stages']
    def field(*names):
        return next(result[x] for x in names if x in result)
    if group=='SO11':
        answer=[str(Fraction(field('third_differential','third_coordinate','third_differential_in_original_S_convention')))]
    elif group=='Sp3':
        answer=[field('finite_incoming_rank','incoming_rank'),field('finite_outgoing_rank','outgoing_rank'),
                field('complete_fortuitous_quotient_dimension','fortuitous_quotient_dimension')]
    else:
        answer=[field(k) for k in ('incoming_rank','outgoing_rank','cohomology','proper_products')]+[field('primitive_quotient','ring_generator_quotient')]
    assert answer==read(HERE/'PANEL.json')['tasks'][group]['comparison'],answer
    return dict(answer=answer,stages=[{k:v for k,v in s.items() if k!='command' and len(str(v))<200} for s in stages])

def run(args):
    sealed=args.sealed.resolve()
    check_sources(sealed)
    cwd=args.new.resolve()
    cwd.mkdir(parents=True,exist_ok=False)
    out=cwd/'work'
    out.mkdir()
    temp=cwd/'tmp'
    temp.mkdir()
    candidate=args.candidate.resolve() if args.candidate else None
    cmd=command(sealed,args.group,args.engine,out,candidate)
    for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
        os.environ[n]='1'
    os.environ.update(PYTHONDONTWRITEBYTECODE='1',PYTHONHASHSEED='0',TMPDIR=str(temp))
    os.sched_setaffinity(0,{args.cpu})
    r=dict(status='started',group=args.group,engine=args.engine,replicate=args.replicate,command=cmd,affinity=sorted(os.sched_getaffinity(0)),
           unix_ns=time.time_ns(),sha256= {k:hashfile(HERE/k) for k in ('PANEL.json','measure.py','sources.json','bootstrap.py')},
           candidate_sha256=hashfile(candidate) if candidate else None)
    def write(): (cwd/'receipt.json').write_text(json.dumps(r,indent=1)+'\n')
    write()
    try:
        with (cwd/'execution.log').open('wb') as log:
            begin=time.monotonic_ns()
            child=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,cwd=cwd)
            peak=0;largest=0;detail=[];samples=0;max_gap=0;last=begin;disk_peak=0
            while True:
                data=simultaneous(child.pid)
                now=time.monotonic_ns()
                max_gap=max(max_gap,now-last);last=now
                total=sum(x[1] for x in data)
                if total>peak:peak=total;detail=data;when=now-begin
                largest=max(largest,max([0]+[p[1] for p in data]))
                if samples%50==0:
                    disk_peak=max(disk_peak,sample_disk(cwd))
                samples+=1
                pid,status,usage=os.wait4(child.pid,os.WNOHANG)
                if pid==child.pid:break
                time.sleep(0.01)
            wall=time.monotonic_ns()-begin
            child.returncode=os.waitstatus_to_exitcode(status)
        user_ns=round(usage.ru_utime*1_000_000_000)
        kernel_ns=round(usage.ru_stime*1_000_000_000)
        r.update(cpu_ns=user_ns+kernel_ns,user_ns=user_ns,system_ns=kernel_ns,wall_ns=wall,exit_code=child.returncode,
                 rss_sample_peak_bytes=peak,concurrent_at_peak=detail,peak_after_ns=when if peak else None,
                 largest_individual_sample_bytes=largest,wait4_hwm_bytes=usage.ru_maxrss*1024,
                 sample_count=samples,max_sample_gap_ns=max_gap,disk_peak_observed_bytes=max(disk_peak,sample_disk(cwd)),
                 work_final_bytes=sample_disk(out),log_sha256=hashfile(cwd/'execution.log'))
        if child.returncode:raise RuntimeError('Driver failed, see execution log.')
        assert not simultaneous(pid)
        r.update(summarize(args.engine,args.group,out))
        r['artifacts_digest']=hashlib.sha256(json.dumps(inventory(out),sort_keys=True).encode()).hexdigest()
        check_sources(sealed)
        r['status']='passed'
    except BaseException:
        r.update(status='failed',traceback=traceback.format_exc())
        raise
    finally:write()
    print(json.dumps({k:v for k,v in r.items() if k in ('engine','group','replicate','status','wall_ns','cpu_ns','rss_sample_peak_bytes')}))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('sealed',type=Path)
    p.add_argument('engine',choices=['reusable','native','structural','candidate'])
    p.add_argument('group',choices=['SO11','SU3','Sp3'])
    p.add_argument('replicate',type=int,choices=[1,2,3])
    p.add_argument('cpu',type=int)
    p.add_argument('new',type=Path)
    p.add_argument('--candidate',type=Path)
    assert __debug__
    run(p.parse_args())
