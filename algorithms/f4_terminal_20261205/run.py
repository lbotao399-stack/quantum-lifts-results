"""Prospective full-cubic terminal rank continuation with exact checkpoints."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import gzip,hashlib,json,resource,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent
RESULT=HERE/'results'
RESULT.mkdir(exist_ok=True)
start=time.process_time_ns();wall=time.monotonic_ns()
registration=json.loads((HERE/'registration.json').read_text())
for path,expected in registration['pins'].items():
    assert hashlib.sha256((HERE/path).read_bytes()).hexdigest()==expected,path
plan=json.loads((HERE/'plan.json').read_text())
resource.setrlimit(resource.RLIMIT_AS,(plan['resources']['address_space_bytes'],)*2)
resource.setrlimit(resource.RLIMIT_CPU,(plan['resources']['hard_CPU_seconds'],)*2)
report={'schema':'f4-literal-albert-terminal-run-v1','status':'running','registration_sha256':hashlib.sha256((HERE/'registration.json').read_bytes()).hexdigest(),
        'completed':[],'rank_checks':[],'initial_rank':543,'rank':543,'points_claimed':0,'complete_terminal_basis':False,'complete_C04':False}

def save(status=None):
    if status is not None: report['status']=status
    report['CPU_ns']=time.process_time_ns()-start
    report['wall_ns']=time.monotonic_ns()-wall
    report['peak_RSS_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
    report.pop('checkpoint_sha256',None)
    report['checkpoint_sha256']=hashlib.sha256(json.dumps(report,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    temp=RESULT/'receipt.tmp';temp.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n');temp.replace(RESULT/'receipt.json')

def binary(name,array):
    raw=array.astype('<u2').tobytes();compressed=gzip.compress(raw,mtime=0)
    target=RESULT/name
    target.write_bytes(compressed)
    return {'file':name,'sha256':hashlib.sha256(compressed).hexdigest(),'raw_sha256':hashlib.sha256(raw).hexdigest(),'shape':list(array.shape),'bytes':len(compressed)}

try:
    import numpy as np
    from flint import nmod_mat
    from native_albert import NativeAlbert
    bank=json.loads((HERE.parent/'f4_native_checkpoint_20261204/albert_bank/candidates.json').read_text())
    baseline=HERE/plan['baseline_receipt']
    old=json.loads(baseline.read_text());p=plan['prime']
    assert old['certificate']['rank']==543 and old['prime']==p
    chunks=[np.frombuffer(gzip.decompress((baseline.parent/row['file']).read_bytes()),dtype='<u2').reshape(-1,1040) for row in old['batches']]
    all_old=np.concatenate(chunks)
    selected=all_old[old['certificate']['candidate_positions']].astype(np.int64)
    old_cols=old['certificate']['functional_positions']
    old_minor=selected[:,old_cols]
    old_inverse=np.frombuffer(gzip.decompress((baseline.parent/old['certificate']['inverse']['file']).read_bytes()),dtype='<u2').reshape(543,543).astype(np.int64)
    assert np.array_equal(old_minor@old_inverse%p,np.eye(543,dtype=np.int64))
    assert np.array_equal(old_inverse@old_minor%p,np.eye(543,dtype=np.int64))
    report['baseline_checkpoint_sha256']=old['checkpoint_sha256']
    report['baseline_selected_candidate_ids']=old['certificate']['candidate_ids']
    report['baseline_functional_positions']=old_cols
    report['baseline_minor_determinant']=old['certificate']['determinant']
    contexts=[NativeAlbert(seed,p) for seed in plan['point_seeds']]
    added=[];added_ids=[];residuals=[];residual_cols=[]
    complete=[];middle=[]
    def certificate():
        vectors=np.concatenate([selected,np.array(added,dtype=np.int64).reshape(-1,1040)])
        columns=old_cols+residual_cols
        rank=len(columns)
        minor=np.ascontiguousarray(vectors[:,columns],dtype=np.uint16)
        square=nmod_mat(rank,rank,memoryview(minor.ravel()),p)
        determinant=int(square.det());assert determinant
        inverse=square.inv()
        inv=np.asarray([[int(inverse[i,j]) for j in range(rank)] for i in range(rank)],dtype=np.int64)
        # Algebraic decisive checker is ordinary exact integer multiplication.
        assert np.array_equal(minor.astype(np.int64)@inv%p,np.eye(rank,dtype=np.int64))
        assert np.array_equal(inv@minor.astype(np.int64)%p,np.eye(rank,dtype=np.int64))
        count=len(complete)
        cert={'rank':rank,'prime':p,'determinant':determinant,'baseline_candidates':543,'added_candidate_ids':added_ids[:],
              'functional_positions':columns,'inverse_entries_checked':2*rank*rank,
              'minor':binary(f'minor-{count:04d}.u16.gz',minor),'inverse':binary(f'inverse-{count:04d}.u16.gz',inv)}
        report['certificate']=cert;report['rank']=rank;report['complete_terminal_basis']=rank==704
        report['rank_checks'].append({'completed':count,'rank':rank,'CPU_ns':time.process_time_ns()-start})
        save()
    for candidate_id in plan['candidate_order']:
        if time.process_time_ns()-start>=plan['resources']['soft_CPU_seconds']*10**9:
            report['status']='registered_resource_cap';break
        before=time.process_time_ns();candidate=bank['candidates'][candidate_id]
        vectors=[];sources=[];scalars=[]
        report['attempted_candidate_id']=candidate_id
        for point,native in enumerate(contexts):
            result=native.evaluate(candidate,bank['half_patterns'])
            gradient=result['gradient'];scalar=result['scalar']
            contraction=gradient@native.coefficients[:4].T%p
            for j,w in enumerate((4,4,4,2)):
                assert int(contraction[j,j])==w*scalar%p
            for j in range(4):
                for i in range(4):
                    if i!=j and (j==3 or i<3): assert contraction[j,i]==0
            assert int(np.trace(contraction))%p==14*scalar%p
            vectors.extend(gradient.reshape(208).tolist())
            sources.extend(result['middle_preimage'].reshape(312).tolist())
            scalars.append(scalar)
        row=np.array(vectors,dtype=np.int64)
        residual=(row-(row[old_cols]@old_inverse%p)@selected)%p
        for column,basis in zip(residual_cols,residuals):
            residual=(residual-residual[column]*basis)%p
        support=np.flatnonzero(residual)
        independent=bool(len(support))
        if independent:
            column=int(support[0]);assert column not in old_cols and column not in residual_cols
            residual=residual*pow(int(residual[column]),-1,p)%p
            residuals.append(residual);residual_cols.append(column);added.append(row);added_ids.append(candidate_id)
        complete.append(row);middle.append(np.array(sources,dtype=np.int64))
        record={'candidate_id':candidate_id,'scalar_values':scalars,'independent_of_retained_prior_rows':independent,
                'rank':543+len(added),'evaluation_CPU_ns':time.process_time_ns()-before,
                'native_gradient':binary(f'candidate-{candidate_id:04d}-gradient.u16.gz',row.reshape(5,4,52)),
                'middle_preimage':binary(f'candidate-{candidate_id:04d}-preimage.u16.gz',np.array(sources,dtype=np.int64).reshape(5,6,52)),
                'all_five_Euler_checks':True,'all65_flavour_checks':True,'all_five_Q0_preimage_checks':True}
        report['completed'].append(record);report['rank']=543+len(added)
        save()
        if len(complete)%8==0:certificate();print(json.dumps({'completed':len(complete),'rank':report['rank'],'CPU_ns':report['CPU_ns']}),flush=True)
        if report['rank']==704:report['status']='saturated';break
    else:report['status']='registered_candidate_prefix_complete'
    certificate()
    report['complete_vectors']=binary('all-gradients.u16.gz',np.asarray(complete))
    report['complete_middle_preimages']=binary('all-preimages.u16.gz',np.asarray(middle))
    save()
except BaseException as error:
    report['status']='failed_preserved_for_review';report['error']=repr(error);report['traceback']=traceback.format_exc();save();raise
finally:
    save()
    print(json.dumps({k:report.get(k) for k in ['status','rank','CPU_ns','wall_ns','peak_RSS_bytes','checkpoint_sha256']}),flush=True)
