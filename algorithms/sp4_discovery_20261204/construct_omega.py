#!/usr/bin/env python3
"""Checkpointed complete registered Sp4 omega construction, never a seed input.

The formulas and defining trace normalization are those of sp3_native.
Every native jet-type summand is retained.  Complete finite source identities
are reconstructed block by block, and source acyclicity is decided rather
than assumed.  This command alone makes no primitive/novelty claim.
"""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction
import argparse
import gc
import gzip
import json
import math
import os
from pathlib import Path
import resource
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[2]
NATIVE = ROOT/'algorithms/native_solver_20261204'
sys.path.insert(0,str(NATIVE))
import numpy as np
import sp3_native as native
import sp3_blocks as blocks
import sp3 as algebra

WEIGHT=(3,3,7,0,0)
LENGTH=11
RANK=4
PRIME=algebra.BASE_PRIME
SEEDS={10:2026120481,11:2026120491,12:2026120501}


def load(path):
    path=Path(path)
    data=path.read_bytes()
    if path.suffix=='.gz': data=gzip.decompress(data)
    return json.loads(data)


def decode(rows):
    return [{native.decoded(word):Fraction(coefficient) for coefficient,word in row} for row in rows]


def output(path,value):
    return native.save_json(path,value)


def usage():
    r=resource.getrusage(resource.RUSAGE_SELF)
    c=resource.getrusage(resource.RUSAGE_CHILDREN)
    return {'self_cpu_seconds':r.ru_utime+r.ru_stime,'completed_child_cpu_seconds':c.ru_utime+c.ru_stime,
            'ru_maxrss_kib_not_aggregate':r.ru_maxrss,'wall_ns':time.monotonic_ns()}


class Run:
    def __init__(self,work):
        self.work=Path(work);self.work.mkdir(parents=True,exist_ok=True)
        self.start=usage()
        p=self.work/'source_pins.json'
        pins=native.source_inputs()+[{'path':str(x.relative_to(ROOT)),'sha256':native.sha256(x),'bytes':x.stat().st_size}
              for x in [Path(__file__).resolve(),NATIVE/'sp3.py',NATIVE/'sp3_blocks.py']]
        if p.exists():
            old=load(p); assert old['pins']==pins,'Source changed after checkpoint; start a new run.'
        else:output(p,{'pins':pins,'weight':WEIGHT,'length':LENGTH,'rank':RANK,'no_archived_target_input':True})
        self.stages=load(self.work/'progress.json')['stages'] if (self.work/'progress.json').exists() else []
        self.log('invocation',resource_start=self.start)

    def log(self,name,**kw):
        value={'stage':name,**usage(),**kw};self.stages.append(value)
        output(self.work/'progress.json',{'stages':self.stages})
        print(json.dumps(value,sort_keys=True),flush=True)

    def formal(self):
        formal={};counts={};characters={}
        for length in (10,11,12):
            p=self.work/f'formal_length{length}.json.gz'
            if p.exists():
                z=load(p);polynomials=decode(z['basis']);counts[length]=z['counts'];characters[length]=z['characters'];degree=z['degree']
                self.log('resume_complete_formal_basis',length=length,dimension=len(polynomials))
            else:
                groups,counts[length]=native.highest_weights(WEIGHT,length)
                assert len(groups)==1
                degree,polynomials=next(iter(groups.items()))
                characters[length]=native.dimensions(WEIGHT,length,RANK)
                stable=native.dimensions(WEIGHT,length,6)
                assert stable[degree]==len(polynomials)
                output(p,{'basis':native.export_rows(polynomials),'counts':counts[length],'characters':characters[length],
                    'stable_characters':stable,'degree':degree,'native_weight':WEIGHT,'length':length})
                self.log('complete_formal_basis',length=length,dimension=len(polynomials),native_dimension=characters[length][degree])
            formal[length]=polynomials
        maps={}
        for length in (10,11):
            p=self.work/f'action_length{length}.json.gz'
            if p.exists():
                maps[length]=decode(load(p)['images']);self.log('resume_complete_action',length=length,columns=len(maps[length]))
            else:
                maps[length]=[native.q(row) for row in formal[length]]
                assert all(not native.q(row) for row in maps[length])
                output(p,{'images':native.export_rows(maps[length]),'Q0_squared_zero_columns':len(maps[length])})
                self.log('complete_exact_Q0_action',length=length,columns=len(maps[length]))
        stable_path=self.work/'stable_certificate.json'
        if stable_path.exists():certificate=load(stable_path)
        else:
            rank_info={}
            for length in (10,11):
                p=self.work/f'formal_rank_length{length}.json'
                if p.exists():rank_info[length]=load(p)
                else:
                    rank_info[length],matrix,words=native.formal_rank(maps[length],PRIME,'optimized')
                    del matrix,words;gc.collect();output(p,rank_info[length])
                self.log('complete_formal_rank',length=length,rank=rank_info[length]['rank'])
            assert rank_info[10]['rank']+rank_info[11]['rank']==len(formal[11]),'Stable acyclicity not proved; complete fortuity reduction unavailable.'
            certificate={'dimension':len(formal[11]),'incoming':rank_info[10],'outgoing':rank_info[11],
                'exact_nilpotence_inputs':len(maps[10])+len(maps[11]),'stable_cohomology_dimension':0,'prime':PRIME}
            output(stable_path,certificate)
        p=self.work/'formal_complex.json.gz'
        if not p.exists():output(p,{'weight':WEIGHT,'native_order_unchanged':True,
            'bases':{str(k):native.export_rows(v) for k,v in formal.items()},
            'incoming':native.export_rows(maps[10]),'outgoing':native.export_rows(maps[11])})
        self.log('complete_formal_acyclicity',incoming_rank=certificate['incoming']['rank'],outgoing_rank=certificate['outgoing']['rank'])
        return formal,maps,certificate

    def relations(self,rows,table,frame,length,label):
        basis=frame['minor_rows']
        if len(rows)==len(basis):return [],[],{'passed':True,'relation_dimension':0,'formal_dimension':len(rows),'integer_absolute_bound':0,'crt_modulus':1,'checks':[],'denominators':[]}
        residues,free=algebra.relation_residues(table,basis,PRIME)
        accumulated,modulus=residues,PRIME;primes=[PRIME];failures=[]
        for prime in algebra.primes():
            if prime!=PRIME:
                lib=native.library(self.work,2*RANK,prime)
                table=native.evaluate(rows,frame['degree'],frame['alphabet'],frame['samples'],RANK,prime,lib)
                new,_=algebra.relation_residues(table,basis,prime,free)
                accumulated,modulus=algebra.crt_extend(accumulated,modulus,new,prime);primes.append(prime)
            try:coefficients=algebra.reconstruct_rows(accumulated,modulus)
            except ValueError as e:failures.append({'modulus':modulus,'reason':str(e)});continue
            polynomials=[native.combine(rows,row) for row in coefficients]
            proof=algebra.certify_zero(polynomials,RANK,length,frame['degree'],frame,self.work,label=label)
            if not proof['passed']:failures.append(proof);continue
            assert all(coefficients[i].get(free[j],0)==int(i==j) for i in range(len(free)) for j in range(len(free)))
            proof.update(reconstruction_primes=primes,failed_reconstructions=failures,formal_dimension=len(rows),relation_dimension=len(free),independent_free_rows=free)
            return coefficients,polynomials,proof
        raise AssertionError('unreachable')

    def frames(self,formal):
        frames={};all_relations=[];all_identity_polys=[];identity_blocks=[]
        lib=native.library(self.work,2*RANK,PRIME)
        for length in (11,12,10):
            rows=formal[length]
            degree=next(iter({native.nferm(word) for row in rows for word in row}))
            groups=defaultdict(list)
            for i,row in enumerate(rows):
                keys={blocks.skeleton(word) for word in row};assert len(keys)==1;groups[keys.pop()].append(i)
            dimensions=blocks.dimensions(WEIGHT,length,RANK,native)
            aggregate=[];basis=[];offset=0
            alphabet=sorted({letter for row in rows for word in row for trace in word for letter in trace})
            for index,(key,indices) in enumerate(sorted(groups.items())):
                dim=dimensions[key];path=self.work/f'frame_length{length}_block{index}.json'
                npypath=self.work/f'frame_length{length}_block{index}.npy'
                polynomials=[rows[i] for i in indices]
                letters=sorted({letter for row in polynomials for word in row for trace in word for letter in trace})
                if path.exists():
                    frame=load(path)
                    if length==11 and not (self.work/f'identities_block{index}.json.gz').exists():table=np.load(npypath)
                    else:table=None
                    self.log('resume_complete_native_block',length=length,block=index,dimension=dim)
                else:
                    self.log('starting_complete_native_block',length=length,block=index,formal_dimension=len(indices),native_dimension=dim)
                    table,frame=native.character_frame(polynomials,dim,degree,letters,RANK,PRIME,lib,SEEDS[length]+104729*index)
                    np.save(npypath,table,allow_pickle=False);output(path,frame)
                    self.log('complete_native_block',length=length,block=index,dimension=dim,determinant=frame['determinant'])
                if length==11:
                    p=self.work/f'identities_block{index}.json.gz'
                    if p.exists():
                        record=load(p);local_coefs=[{int(i):Fraction(v) for i,v in row} for row in record['coefficients']]
                        polynomials_zero=decode(record['polynomials']);proof=record['proof']
                    else:
                        local_coefs,polynomials_zero,proof=self.relations(polynomials,table,frame,length,'all finite source identities in complete jet-type summand')
                        output(p,{'coefficients':[[[i,str(v)] for i,v in sorted(row.items())] for row in local_coefs],
                            'polynomials':native.export_rows(polynomials_zero),'proof':proof})
                    start=len(all_relations)
                    all_relations.extend({indices[i]:v for i,v in row.items()} for row in local_coefs)
                    all_identity_polys.extend(polynomials_zero)
                    identity_blocks.append({'source_indices':indices,'relation_indices':list(range(start,len(all_relations))),'frame':frame,'proof':proof})
                    self.log('all_exact_source_block_identities',block=index,count=len(local_coefs),certified_count=len(all_relations))
                basis.extend(indices[i] for i in frame['minor_rows'])
                augmented=dict(frame,skeleton=key,source_indices=indices,coordinate_offset=offset)
                aggregate.append(augmented);offset+=dim
                del table;gc.collect()
            frames[length]={'rank':RANK,'degree':degree,'dimension':offset,'formal_rows':len(rows),'minor_rows':basis,
                'determinant':math.prod(x['determinant'] for x in aggregate)%PRIME,'prime':PRIME,'samples':{'blocks':aggregate},
                'alphabet':alphabet,'complete_skeleton_count':len(groups),'lossless_direct_sum':'All jet-order/type multidegrees are retained.'}
            output(self.work/f'frame_length{length}.json.gz',frames[length])
            self.log('complete_native_frame',length=length,dimension=offset)
        output(self.work/'native_frames.json.gz',frames)
        proof={'passed':True,'relation_dimension':len(all_relations),'formal_dimension':len(formal[11]),'blocks':identity_blocks,
            'proof_scope':'The full direct sum of all five source jet-type blocks, with complete native frame and bounded CRT identity proof in each.'}
        output(self.work/'identity_proof.json',proof)
        output(self.work/'all_identities.json.gz',{'coefficients':[[[i,str(v)] for i,v in sorted(row.items())] for row in all_relations],
            'polynomials':native.export_rows(all_identity_polys)})
        return frames,all_relations,all_identity_polys,proof


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workdir',type=Path,required=True);p.add_argument('--through',choices=('formal','frames'),default='formal')
    a=p.parse_args();run=Run(a.workdir)
    try:
        formal,maps,stable=run.formal()
        if a.through=='frames':run.frames(formal)
        run.log('requested_phase_complete',phase=a.through)
    except BaseException as e:
        run.log('failure',error=repr(e),traceback=traceback.format_exc());raise

if __name__=='__main__':main()
