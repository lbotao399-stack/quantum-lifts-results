#!/usr/bin/env python3
"""Exact full trace-shape coordinates of the complete Sp4 outgoing image.

Every reported coordinate vector is checked as an equality of the full
rational native trace polynomials.  The later finite action reuses complete
native basis evaluations from this same task, never an archived answer.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import resource
import time
import numpy as np
from flint import fmpq_mat,nmod_mat
from scipy.sparse import csr_matrix
from construct_omega import load,decode,output,native,ROOT,PRIME


def coordinates(rows,basis):
    groups=defaultdict(list)
    for i,row in enumerate(basis):
        keys={native.shape(w) for w in row};assert len(keys)==1;groups[keys.pop()].append(i)
    fragments=defaultdict(dict)
    for i,row in enumerate(rows):
        for word,value in row.items():fragments[native.shape(word)].setdefault(i,{})[word]=value
    assert set(fragments).issubset(groups)
    result=[{} for _ in rows];checks=0;largest=0
    for shape,ids in sorted(groups.items()):
        if shape not in fragments:continue
        source_ids=sorted(fragments[shape]);polynomials=[basis[i] for i in ids]
        words=sorted({word for row in polynomials for word in row})
        assert all(set(fragments[shape][i]).issubset(words) for i in source_ids)
        rational=[[Fraction(row.get(w,0)) for w in words] for row in polynomials]
        modular=[[v.numerator*pow(v.denominator,-1,PRIME)%PRIME for v in row] for row in rational]
        pivots=native.pivots(nmod_mat(modular,PRIME));assert len(pivots)==len(ids)
        square=fmpq_mat([[str(rational[j][pivots[i]]) for j in range(len(ids))] for i in range(len(ids))])
        rhs=fmpq_mat([[str(fragments[shape][j].get(words[pivots[i]],0)) for j in source_ids] for i in range(len(ids))])
        answer=square.solve(rhs)
        for j,index in enumerate(source_ids):
            coefs={ids[i]:Fraction(str(answer[i,j])) for i in range(len(ids)) if answer[i,j]}
            assert native.combine(basis,coefs)==fragments[shape][index]
            result[index].update(coefs);checks+=1
        largest=max(largest,len(ids))
    for row,coefs in zip(rows,result):assert native.combine(basis,coefs)==row
    return result,{'full_image_count':len(rows),'exact_shape_fragment_equalities':checks,
                   'largest_square_coordinate_solve':largest,'every_full_rational_trace_identity_checked':True}


def construct(work):
    work=Path(work);start=time.process_time();wall=time.monotonic()
    source_paths=[work/'formal_length12.json.gz',work/'action_length11.json.gz',work/'stable_certificate.json']
    pins={p.name:native.sha256(p) for p in source_paths}
    basis=decode(load(source_paths[0])['basis']);images=decode(load(source_paths[1])['images'])
    selected=load(source_paths[2])['outgoing']['rows'];rows=[images[i] for i in selected]
    answer,proof=coordinates(rows,basis)
    assert pins=={p.name:native.sha256(p) for p in source_paths}
    record={'fresh_task_input_sha256':pins,'selected_formal_source_ids':selected,
        'coordinates':[[[i,str(v)] for i,v in sorted(row.items())] for row in answer],
        'proof':proof,'self_cpu_seconds':time.process_time()-start,'wall_seconds':time.monotonic()-wall,
        'ru_maxrss_kib_not_aggregate':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'code_sha256':native.sha256(Path(__file__))}
    output(work/'formal_outgoing_coordinates.json.gz',record)
    print({k:v for k,v in record.items() if k!='coordinates' and k!='selected_formal_source_ids'},flush=True)
    return record


def assemble(formal_work,frame_work,output_path):
    formal_work=Path(formal_work);frame_work=Path(frame_work);output_path=Path(output_path)
    if output_path.exists():raise ValueError('Refusing to replace a previously completed finite action.')
    start=time.process_time();record=load(formal_work/'formal_outgoing_coordinates.json.gz')
    frame=load(frame_work/'frame_length12.json.gz');coefs=[{int(i):Fraction(v) for i,v in row} for row in record['coordinates']]
    pieces=[];checks=[]
    for index,block in enumerate(frame['samples']['blocks']):
        ids=block['source_indices'];lookup={j:i for i,j in enumerate(ids)}
        values=np.load(frame_work/f'frame_length12_block{index}.npy')
        assert values.shape==(len(ids),block['dimension'])
        entries=[];columns=[];starts=[0]
        for row in coefs:
            for j,v in row.items():
                if j in lookup:columns.append(lookup[j]);entries.append(v.numerator*pow(v.denominator,-1,PRIME)%PRIME)
            starts.append(len(entries))
        assert max(np.diff(starts),default=0)*(PRIME-1)**2<2**63
        matrix=csr_matrix((np.asarray(entries,np.int64),columns,starts),shape=(len(coefs),len(ids)))
        pieces.append((matrix@values)%PRIME)
        checks.append({'block':index,'source_basis_rows':len(ids),'native_coordinates':block['dimension'],
                       'exact_coordinate_nonzeros':len(entries),'basis_evaluations_sha256':native.sha256(frame_work/f'frame_length12_block{index}.npy')})
    table=np.column_stack(pieces);np.save(output_path,table,allow_pickle=False)
    output(output_path.with_suffix('.provenance.json'),{'passed':True,'action_shape':list(table.shape),
        'exact_coordinate_certificate_sha256':native.sha256(formal_work/'formal_outgoing_coordinates.json.gz'),
        'blocks':checks,'self_cpu_seconds':time.process_time()-start,'code_sha256':native.sha256(Path(__file__)),
        'verification_obligation':'Independent full native finite outgoing minor replay remains required.'})
    print({'passed':True,'action_shape':table.shape,'self_cpu_seconds':time.process_time()-start},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--formal-workdir',type=Path,required=True)
    p.add_argument('--frame-workdir',type=Path);p.add_argument('--output-action',type=Path);a=p.parse_args()
    if a.output_action:
        assert a.frame_workdir;assemble(a.formal_workdir,a.frame_workdir,a.output_action)
    else:construct(a.formal_workdir)
