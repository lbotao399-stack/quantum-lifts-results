"""Independent integer-Python replay of every retained terminal minor entry."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time
import numpy as np
from flint import nmod_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent/'f4_native_checkpoint_20261204/terminal'))
from opened_terminal import OpenedTerminal


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path,data):
    body={k:v for k,v in data.items() if k!='receipt_sha256'}
    data['receipt_sha256']=hashlib.sha256(json.dumps(body,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    temp=path.with_name(path.name+'.tmp')
    temp.write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
    temp.replace(path)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificate',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--soft-cpu',type=int,default=500)
    args=parser.parse_args()
    if not 0<args.soft_cpu<=500:
        raise ValueError('verification stages require at most500 soft CPU seconds')
    resource.setrlimit(resource.RLIMIT_CPU,(600,610))
    resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    start=time.process_time()
    wall=time.monotonic()
    cert_path=args.certificate/'certificate.json'
    cert=json.loads(cert_path.read_text())
    for name,expected in cert['source_hashes'].items():
        if sha(ROOT/name)!=expected:
            raise ValueError('frozen source changed: '+name)
    if sha(args.certificate/'minor.u16.gz')!=cert['minor_compressed_sha256'] or sha(args.certificate/'recipes.json')!=cert['recipe_sha256']:
        raise ValueError('certificate data changed')
    raw=gzip.decompress((args.certificate/'minor.u16.gz').read_bytes())
    if hashlib.sha256(raw).hexdigest()!=cert['minor_uncompressed_sha256']:
        raise ValueError('minor content changed')
    rank=cert['rank_lower_bound']
    minor=np.frombuffer(raw,dtype='<u2').reshape(rank,rank)
    recipes=json.loads((args.certificate/'recipes.json').read_text())
    columns=cert['column_point_coordinate_indices']
    if len(recipes)!=rank or len(columns)!=rank or cert['prime']!=1009:
        raise ValueError('certificate dimensions disagree')
    pins={'certificate_sha256':sha(cert_path),'verifier_sha256':sha(__file__),
          'integer_reference_sha256':sha(HERE.parent/'f4_native_checkpoint_20261204/terminal/opened_terminal.py')}
    if args.output.exists():
        result=json.loads(args.output.read_text())
        body={k:v for k,v in result.items() if k!='receipt_sha256'}
        expected=hashlib.sha256(json.dumps(body,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        if result.get('receipt_sha256')!=expected:
            raise ValueError('independent receipt checksum changed')
        if result['pins']!=pins or result['passed']:
            raise ValueError('changed or completed independent receipt')
        if result['completed_rows']!=len(result['row_hashes']) or result['entries_checked']!=result['completed_rows']*rank:
            raise ValueError('independent completed prefix is inconsistent')
        for i,digest in enumerate(result['row_hashes']):
            if digest!=hashlib.sha256(minor[i].tobytes()).hexdigest():
                raise ValueError('saved independent row hash differs from minor')
    else:
        result={'schema':'f4-native-terminal-minor-independent-v1','pins':pins,'passed':False,
                'rank':rank,'completed_rows':0,'entries_checked':0,'row_hashes':[],'runs':[],
                'implementation':'Unchanged integer Python OpenedTerminal; no compiled word or rank transport imports.'}
    points=sorted({column//208 for column in columns})
    oracles={point:OpenedTerminal(cert['point_seeds'][point],1009) for point in points}
    for index in range(result['completed_rows'],rank):
        if time.process_time()-start>args.soft_cpu:
            break
        actual=np.zeros(rank,dtype='<u2')
        for point,oracle in oracles.items():
            values=oracle.evaluate(recipes[index]['traces'])
            all_coordinates=np.asarray(values['first_jet_coordinates'],dtype='<u2').reshape(208)
            positions=[i for i,column in enumerate(columns) if column//208==point]
            actual[positions]=all_coordinates[[columns[i]%208 for i in positions]]
            # Bound working memory while preserving all full-coordinate checks.
            oracle.clear()
        if not np.array_equal(actual,minor[index]):
            raise ArithmeticError('independent native row mismatch: '+str(index))
        result['completed_rows']=index+1
        result['entries_checked']=(index+1)*rank
        result['row_hashes'].append(hashlib.sha256(actual.tobytes()).hexdigest())
        write(args.output,result)
        if (index+1)%16==0:
            print(json.dumps({'rows':index+1,'rank':rank,'CPU_seconds':time.process_time()-start}),flush=True)
    if result['completed_rows']==rank:
        flat=memoryview(np.ascontiguousarray(minor)).cast('B').cast('H')
        determinant=int(nmod_mat(rank,rank,flat,1009).det())
        if determinant!=cert['minor_determinant'] or not determinant:
            raise ArithmeticError('independent determinant mismatch')
        result.update(passed=True,determinant=determinant,prime=1009)
    result['runs'].append({'cpu_seconds':time.process_time()-start,'wall_seconds':time.monotonic()-wall,
                           'rows_at_end':result['completed_rows'],
                           'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024})
    write(args.output,result)
    print(json.dumps({k:result[k] for k in ('passed','completed_rows','rank','entries_checked')}),flush=True)


if __name__=='__main__':
    main()
