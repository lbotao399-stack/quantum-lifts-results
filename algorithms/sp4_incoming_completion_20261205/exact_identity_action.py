#!/usr/bin/env python3
"""Reconstruct whole selected identities over Z and certify the exact Q0 rank.

The primitive integer highest projector is exactly the one already used by the
native producer. Its normalization is inherited; no modular kernel is assumed
to lift. Integer null vectors are checked against every full image word.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import argparse,gzip,hashlib,json,math,pickle,resource,sys,time
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'algorithms/sp4_incoming_20261204'))
import packed_rank as engine
sys.path.insert(0,str(Path(__file__).resolve().parent))
import complete_identity_bank as bank_engine
from flint import fmpz_mat,nmod_mat
P=engine.PRIME

def primitive(row):
    row={w:int(c) for w,c in row.items() if c}
    if not row:return row
    g=math.gcd(*row.values())
    if row[min(row)]<0:g=-g
    return {w:c//g for w,c in row.items()}

def action(row,i,j):
    result=Counter()
    for w,c in row.items():
        for v,a in engine.action_word(w,i,j):result[v]+=a*c
    return {w:c for w,c in result.items() if c}

def highest(row):
    for i,j,shift in ((1,2,2),(0,2,3),(0,1,2)):
        out,raised,order=Counter(row),row,0
        while raised:
            raised=action(raised,i,j)
            if not raised:break
            order+=1;lowered=raised
            for _ in range(order):lowered=action(lowered,j,i)
            factor=order*(engine.WEIGHT[2+i]-engine.WEIGHT[2+j]+shift+order-1)
            assert factor>0
            out=Counter({w:c*factor for w,c in out.items()})
            for w,c in lowered.items():out[w]+=(-1 if order%2 else 1)*c
        row=primitive(out)
    assert not action(row,0,1) and not action(row,1,2)
    return primitive(row)

def pfaffian(letters,pattern):
    result=Counter();parity=[engine.PARITY[i] for i in letters]
    for c,cycles,inversions in engine.original.relation.__globals__['contractions'](4,len(letters),pattern):
        c*=(-1)**sum(parity[i]*parity[j] for i,j in inversions)
        word=tuple(bytes(letters[i] for i in cycle) for cycle in cycles)
        s,w=engine.canonical(word)
        if s:result[w]+=s*c
    return {w:c for w,c in result.items() if c}

def q(row):
    result=Counter()
    for w,c in row.items():
        for v,a in engine.q_word(w):result[v]+=a*c
    return {w:c for w,c in result.items() if c}

def full_features(row):
    result=[0]*engine.BUCKETS
    for w,c in row.items():
        i,s=engine.feature(w);result[i]+=s*c
    return result

def digest(row):
    h=hashlib.sha256(b'sp4-packed-integer-polynomial-v1\0')
    for w,c in sorted(row.items()):
        raw=bytes([len(w)])+b''.join(bytes([len(t)])+t for t in w)
        value=str(c).encode()
        h.update(len(raw).to_bytes(4,'big'));h.update(raw);h.update(len(value).to_bytes(4,'big'));h.update(value)
    return h.hexdigest()

def atomic(path,data):
    temporary=path.with_suffix(path.suffix+'.tmp');temporary.write_bytes(data);temporary.replace(path)

def write(path,data):atomic(path,(json.dumps(data,sort_keys=True,separators=(',',':'))+'\n').encode())

def run(work,length,soft_cpu,stage):
    cpu=time.process_time_ns();wall=time.monotonic_ns()
    src=work/f'complete-identity-Y{length}.json';data=json.loads(src.read_text())
    assert data['complete_source'] and data['dimension']=={10:16,11:132,12:311}[length]
    code=engine.original.sha(__file__);state_path=work/f'exact-action-Y{length}.json'
    if state_path.exists():
        state=json.loads(state_path.read_text());assert state['source_sha256']==code and state['basis_sha256']==engine.original.sha(src)
    else:
        state={'schema':'Sp4-complete-identity-action-characteristic-zero-v1','field':'Q','source_sha256':code,'basis_sha256':engine.original.sha(src),'native_pins':engine.original.pins(),'length':length,'weight':engine.WEIGHT,'source_dimension':data['dimension'],'columns':[],'runs':[],'complete':False}
    exactdir=work/f'exact-Y{length}';exactdir.mkdir(exist_ok=True)
    if stage=='columns':
        modular=pickle.loads(gzip.decompress((work/f'complete-identity-Y{length}.pkl.gz').read_bytes()))
        for index in range(len(state['columns']),len(data['recipes'])):
            if time.process_time_ns()-cpu>soft_cpu*10**9:break
            r=data['recipes'][index];s=highest(pfaffian(r['letters'],r['pattern']));out=q(s);assert not q(out)
            expected=modular['sources'][index];reduced={w:c%P for w,c in s.items() if c%P}
            assert expected and reduced and set(expected)==set(reduced)
            word=min(expected);factor=reduced[word]*pow(expected[word],-1,P)%P
            assert reduced=={w:c*factor%P for w,c in expected.items()}
            assert {w:c%P for w,c in out.items() if c%P}=={w:c*factor%P for w,c in modular['images'][index].items()}
            raw=gzip.compress(pickle.dumps({'source':s,'image':out},protocol=5),mtime=0)
            atomic(exactdir/f'{index:03d}.pkl.gz',raw)
            state['columns'].append({'source_terms':len(s),'image_terms':len(out),'source_digest':digest(s),'image_digest':digest(out),'file_sha256':hashlib.sha256(raw).hexdigest(),'modular_scale':factor,'image_features':full_features(out),'full_modular_source_and_image_compared':True,'exact_nilpotence':True})
            write(state_path,state)
            if (index+1)%10==0 or index+1==len(data['recipes']):
                print(json.dumps({'stage':'integer_columns','completed':index+1,'total':len(data['recipes']),'cpu_seconds':(time.process_time_ns()-cpu)/10**9,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
    elif stage=='kernel':
        assert len(state['columns'])==data['dimension']
        matrix=fmpz_mat([x['image_features'] for x in state['columns']]).transpose()
        kernels,nullity=matrix.nullspace();vectors=[]
        for j in range(nullity):
            vector=[int(kernels[i,j]) for i in range(data['dimension'])]
            divisor=math.gcd(*vector)
            if next(x for x in vector if x)<0:divisor=-divisor
            vector=[x//divisor for x in vector]
            assert all(sum(int(matrix[i,k])*vector[k] for k in range(len(vector)))==0 for i in range(matrix.nrows()))
            vectors.append(vector)
        state['integer_kernel_vectors']=vectors;state['integer_feature_rank']=data['dimension']-nullity
        state['full_kernel_checks']=[];write(state_path,state)
        print(json.dumps({'stage':'exact_feature_kernel','dimension':data['dimension'],'rank':state['integer_feature_rank'],'kernel_dimension':nullity,'max_integer_bits':max(abs(x).bit_length() for v in vectors for x in v)}),flush=True)
    elif stage=='verify':
        assert 'integer_kernel_vectors' in state
        for j in range(len(state['full_kernel_checks']),len(state['integer_kernel_vectors'])):
            if time.process_time_ns()-cpu>soft_cpu*10**9:break
            vector=state['integer_kernel_vectors'][j];residual=Counter()
            for i,c in enumerate(vector):
                if not c:continue
                f=exactdir/f'{i:03d}.pkl.gz';assert engine.original.sha(f)==state['columns'][i]['file_sha256']
                row=pickle.loads(gzip.decompress(f.read_bytes()))['image'];assert digest(row)==state['columns'][i]['image_digest']
                for w,a in row.items():residual[w]+=c*a
            residual={w:c for w,c in residual.items() if c}
            if residual:
                raise AssertionError(('integer feature kernel is not full polynomial kernel',j,len(residual)))
            state['full_kernel_checks'].append({'kernel_column':j,'full_residual_terms':0})
            write(state_path,state)
            print(json.dumps({'stage':'full_integer_kernel','column':j,'total':len(state['integer_kernel_vectors']),'cpu_seconds':(time.process_time_ns()-cpu)/10**9}),flush=True)
        if len(state['full_kernel_checks'])==len(state['integer_kernel_vectors']):
            state['exact_rank']=state['integer_feature_rank'];state['complete']=True
            state['rank_argument']='Independent full source dimension follows from the inherited complete character and nonzero source minor. Integer feature rank gives a lower bound on the full Q0 rank. The displayed independent integer kernel vectors vanish on every complete image word and give the matching upper bound.'
    state['runs'].append({'stage':stage,'cpu_ns':time.process_time_ns()-cpu,'wall_ns':time.monotonic_ns()-wall,'columns_at_end':len(state['columns']),'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    write(state_path,state)
    print(json.dumps(state['runs'][-1]),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--work',type=Path,required=True);p.add_argument('--length',type=int,choices=(10,11,12),required=True);p.add_argument('--soft-cpu',type=int,default=500);p.add_argument('--stage',choices=('columns','kernel','verify'),required=True);a=p.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU,(600,610));resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    run(a.work,a.length,a.soft_cpu,a.stage)
