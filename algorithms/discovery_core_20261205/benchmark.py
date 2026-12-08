#!/usr/bin/env python3
"""Fresh-process complete native-map stage comparison; never a discovery trial."""
import argparse
import gc
import gzip
import hashlib
import json
from pathlib import Path
import resource
import tarfile
import time

import numpy as np
from flint import nmod_mat
import sparse_rank

ROOT=sparse_rank.ROOT


def load(group,length):
    if group=='Sp3':
        path=ROOT/'algorithms/native_solver_20261204/certificates/sp3/complete_certificate.tar.gz'
        with tarfile.open(path) as archive:
            data=json.loads(gzip.decompress(archive.extractfile('native/formal_complex.json.gz').read()))
        encoded=data['incoming' if length==8 else 'outgoing']
        del data
        rows=[{sparse_rank.native.decoded(word):int(value) for value,word in row} for row in encoded]
        del encoded
    else:
        path=ROOT/'algorithms/primitive_search_continuation_20261204/data/complete-formal-complex.json.gz'
        data=json.loads(gzip.decompress(path.read_bytes()))
        dictionary=[sparse_rank.native.decoded(word) for word in data['dictionary']]
        rows=[{dictionary[int(i)]:int(value) for i,value in row} for row in data['images'][str(length)]]
        del data,dictionary
    gc.collect()
    return rows,path


def independent_minor(matrix,record,rows,prime):
    """Recompute each full original-coordinate minor directly, never its Schur core."""
    offset,product=0,1
    for component in record['components']:
        rank=component['rank']
        chosen_rows=record['rows'][offset:offset+rank]
        chosen_columns=record['columns'][offset:offset+rank]
        values=matrix[np.ix_(chosen_rows,chosen_columns)].toarray()
        determinant=int(nmod_mat(values.tolist(),prime).det()) if rank else 1
        assert determinant==component['determinant']
        product=product*determinant%prime
        offset+=rank
    assert offset==record['rank'] and product==record['determinant']
    return {'checked':True,'minor_dimension_sum':offset,'determinant':product,
            'method':'Direct FLINT determinant of every original-coordinate support-component minor.'}


def run(args):
    started,wall=time.process_time_ns(),time.monotonic_ns()
    rows,path=load(args.group,args.length)
    loaded=time.process_time_ns()
    if args.mode=='baseline':
        record,matrix,words=sparse_rank.native.formal_rank(rows,1000003)
    else:
        record,matrix,words=sparse_rank.formal_rank(rows,1000003,workdir=args.work,
                                                  max_update_work=args.max_update_work)
    ranked=time.process_time_ns()
    if args.verify:
        record['independent_minor']=independent_minor(matrix,record,rows,1000003)
    verified=time.process_time_ns()
    record.update(schema='complete-native-map-rank-stage-receipt-v1',group=args.group,
                  source_length=args.length,mode=args.mode,prime=1000003,
                  full_source_rows=len(rows),full_target_words=len(words),complete_nnz=int(matrix.nnz),
                  input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  source_pins={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                               (Path(__file__),sparse_rank.HERE/'sparse_rank.py',sparse_rank.HERE/'sparse_schur.cpp')},
                  parent_loading_cpu_ns=loaded-started,parent_rank_cpu_ns=ranked-loaded,
                  parent_independent_check_cpu_ns=verified-ranked,
                  parent_total_cpu_ns=verified-started,wall_ns=time.monotonic_ns()-wall,
                  child_cpu_seconds=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime+resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
                  parent_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  child_peak_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                  claim='Matrix-stage modular rank/minor only. No full-run speedup, new class or rational upper bound is inferred.')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(record,sort_keys=True,separators=(',',':'))+'\n')
    print(json.dumps({k:v for k,v in record.items() if k not in ('components','rows','columns','source_pins')},sort_keys=True),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--group',choices=('Sp3','Sp4'),required=True)
    parser.add_argument('--length',type=int,required=True)
    parser.add_argument('--mode',choices=('baseline','sparse'),required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--max-update-work',type=int,default=0)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args();args.work.mkdir(parents=True,exist_ok=True)
    if args.group=='Sp3' and args.length not in (8,9):parser.error('Sp3 packet contains full maps at source lengths 8 and 9.')
    if args.group=='Sp4' and args.length not in (10,11,12):parser.error('Sp4 maps have source lengths 10,11,12.')
    run(args)
