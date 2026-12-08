"""Complete rational rank by primitive integral sparse elimination.

No nilpotence, dimensions, modular-zero assumption or acyclicity is needed for
the returned exact rank.  All arithmetic within the backend uses GMP integers
and rationals; source coefficients and native indices remain unchanged.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import operator
from pathlib import Path
import resource
import struct
import subprocess
import tempfile
import time
import numpy as np
from flint import fmpz, nmod_mat
import sparse_rank


def executable(directory):
    source=sparse_rank.HERE/'exact_schur.cpp'
    output=Path(directory)/('exact_schur_'+hashlib.sha256(source.read_bytes()).hexdigest()[:16])
    if not output.exists():
        subprocess.run(['c++','-O3','-std=c++17',str(source),'-lgmpxx','-lgmp','-o',str(output)],check=True)
    return output


def exact_minor(matrix,binary,directory,bit_limit=4096):
    bit_limit=operator.index(bit_limit)
    if bit_limit<0:raise ValueError('The coefficient bit limit must be nonnegative.')
    if matrix.format!='csr' or matrix.dtype.kind not in 'iu':raise TypeError('Integer CSR input required.')
    if matrix.dtype.kind=='u' and matrix.nnz and int(matrix.data.max())>=2**63:
        raise ValueError('Input coefficient exceeds the signed-int64 wire format.')
    matrix=matrix.astype(np.int64,copy=True);matrix.eliminate_zeros()
    matrix.sort_indices()
    for r in range(matrix.shape[0]):
        lo,hi=matrix.indptr[r:r+2]
        if hi-lo>1 and np.any(np.diff(matrix.indices[lo:hi])==0):
            raise ValueError('Combine duplicate coefficients exactly before calling the integral backend.')
    source,target=Path(directory)/'exact-input.bin',Path(directory)/'exact-output.json'
    with source.open('wb') as out:
        out.write(struct.pack('<QQQ',*matrix.shape,matrix.nnz))
        for r in range(matrix.shape[0]):
            lo,hi=matrix.indptr[r:r+2];out.write(struct.pack('<Q',hi-lo))
            values=np.empty(hi-lo,dtype=[('column','<u4'),('coefficient','<i8')])
            values['column']=matrix.indices[lo:hi];values['coefficient']=matrix.data[lo:hi]
            out.write(values.tobytes())
    subprocess.run([str(binary),str(source),str(target),str(bit_limit)],check=True)
    return json.loads(target.read_text())


def formal_rank(rows,*,workdir,bit_limit=4096,verify_prime=1000003):
    for row in rows:
        for value in row.values():operator.index(value)
    matrix,words=sparse_rank.native.sparse_matrix(rows)
    binary=executable(workdir);word_ids={word:i for i,word in enumerate(words)}
    selected_rows,selected_columns,records=[],[],[]
    determinant=fmpz(1)
    with tempfile.TemporaryDirectory(prefix='native-exact-rank-',dir=workdir) as work:
        for source in sparse_rank.support_components(rows):
            columns=sorted({word_ids[word] for i in source for word,value in rows[i].items() if value})
            block=matrix[np.ix_(source,columns)]
            record=exact_minor(block,binary,work,bit_limit)
            selected_rows.extend(source[i] for i in record['rows'])
            selected_columns.extend(columns[i] for i in record['columns'])
            det=fmpz(record['determinant']);assert det
            if verify_prime is not None:
                original_minor=block[np.ix_(record['rows'],record['columns'])].toarray()
                modular=int(nmod_mat(original_minor.tolist(),verify_prime).det()) if record['rows'] else 1
                assert modular==int(det%verify_prime)
                record['independent_original_minor_mod_prime']={'prime':verify_prime,'determinant':modular}
            determinant*=det
            records.append({'source_rows':len(source),'target_columns':len(columns),
                            **{k:v for k,v in record.items() if k not in ('rows','columns')}})
            if not record['completed']:break
    completed=all(r['completed'] for r in records)
    return {'schema':'exact-rational-sparse-native-rank-v1','completed':completed,
            'rank':len(selected_rows) if completed else None,'rank_lower_bound':len(selected_rows),
            'rows':selected_rows,'columns':selected_columns,'determinant':str(determinant),
            'components':records,'full_source_rows':len(rows),'full_target_words':len(words),
            'complete_nnz':int(matrix.nnz),'dense_map_entries_initialized':0,
            'maximum_intermediate_coefficient_bits':max((r['maximum_intermediate_coefficient_bits'] for r in records),default=0),
            'integer_update_operations':sum(r['integer_update_operations'] for r in records),
            'rational_upper_bound':'Complete exact integer elimination leaves a literally zero residual in every support component.' if completed else None},matrix,words


if __name__=='__main__':
    import benchmark
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--group',choices=('Sp3','Sp4'),required=True)
    parser.add_argument('--length',type=int,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--bit-limit',type=int,default=4096)
    args=parser.parse_args();args.work.mkdir(parents=True,exist_ok=True)
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    rows,path=benchmark.load(args.group,args.length);loaded=time.process_time_ns()
    receipt,matrix,words=formal_rank(rows,workdir=args.work,bit_limit=args.bit_limit)
    receipt.update(group=args.group,source_length=args.length,input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                   parent_loading_cpu_ns=loaded-cpu,parent_rank_and_verification_cpu_ns=time.process_time_ns()-loaded,
                   child_cpu_seconds=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime+resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
                   wall_ns=time.monotonic_ns()-start,parent_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   source_pins={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                                (Path(__file__),sparse_rank.HERE/'exact_schur.cpp',sparse_rank.HERE/'sparse_rank.py')})
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if k not in ('rows','columns','components','determinant','source_pins')},sort_keys=True),flush=True)
