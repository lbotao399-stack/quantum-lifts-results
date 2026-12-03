"""Directly construct every stable first-image coordinate from native words.

This checker makes NO symmetry or covariance assumption about the reversal
primitive.  Every ordered representative of every stable quotient word is
enumerated, then every inverse-Fierz parent.  The source scalar projector is
generated from all marker monomials and raising equations.  No archived
first vector, source, dual, rank, pivots or expected answer is an input.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from multiprocessing import get_context
from pathlib import Path
import argparse
import json
import resource
import sys
import time


def initialize(source_record):
    global SOURCE
    from source_projector_native import ordered_source
    SOURCE=ordered_source(source_record)


def calculate(bounds):
    from orthogonal_glueball_adjoint_replay import leading_terms
    from rank_four_lowered_replay import Q1d_multi,terminal
    start,end=bounds
    totals={n:Counter() for n in COLOURS}
    hits={n:0 for n in COLOURS}
    hashes={n:sha256() for n in COLOURS}
    for parent in PARENTS[start:end]:
        images={}
        for n in COLOURS:
            projected=Counter()
            for raw,c in Q1d_multi(parent,n,'SO_odd').items():
                sign,word=terminal(raw)
                if sign:
                    projected[POSITIONS[word]]+=sign*c
            images[n]={i:c for i,c in projected.items() if c}
        if not any(images.values()):
            continue
        source=sum(c*SOURCE.coefficient(word) for word,c in leading_terms(parent).items())
        if source:
            for n,projected in images.items():
                if not projected:
                    continue
                hits[n]+=1
                for i,c in projected.items():
                    totals[n][i]+=source*c
                hashes[n].update((json.dumps([parent,str(source),[[i,str(c)]for i,c in sorted(projected.items())]],separators=(',',':'))+'\n').encode())
    return {'range':[start,end],
            'coordinates':{str(n):[[i,str(c)]for i,c in sorted(total.items()) if c]for n,total in totals.items()},
            'nonzero_source_parents':{str(n):hits[n] for n in COLOURS},
            'sha256':{str(n):hashes[n].hexdigest() for n in COLOURS},
            'worker_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def run(drivers,out,colours=(11,14),power=6,page=3,workers=2,block=800):
    global PARENTS,POSITIONS,COLOURS
    if not __debug__:
        raise RuntimeError('Assertions are required.')
    started=time.monotonic();cpu=time.process_time()
    sys.path.insert(0,str(Path(drivers).resolve()))
    from orthogonal_glueball_adjoint_replay import parents
    from orthogonal_glueball_third_pair import targets
    from source_projector_native import generate
    COLOURS=tuple(colours)
    # targets() receives an EMPTY score list: only the exact full quotient
    # basis and every ordered representative are generated here.
    basis,ordered,_=targets(power,{'scores':[]})
    POSITIONS={word:i for i,word in enumerate(basis)}
    PARENTS=parents(ordered)
    source_record=generate([power,power,0,0,0],page,min(colours))
    assert source_record['generated_singlet_dimension']==1
    print('Complete target coordinates, ordered words, inverse parents:',len(basis),len(ordered),len(PARENTS),flush=True)
    out=Path(out);out.parent.mkdir(parents=True,exist_ok=True)
    intervals=[(i,min(i+block,len(PARENTS)))for i in range(0,len(PARENTS),block)]
    total={n:[Fraction()for _ in basis]for n in colours}
    hits={n:0 for n in colours}
    blocks=[]
    inventory_hash=sha256(json.dumps(PARENTS,separators=(',',':')).encode()).hexdigest()
    with ProcessPoolExecutor(workers,mp_context=get_context('fork'),initializer=initialize,initargs=(source_record,)) as pool:
        for result in pool.map(calculate,intervals):
            blocks.append(result)
            for n in colours:
                hits[n]+=result['nonzero_source_parents'][str(n)]
                for i,c in result['coordinates'][str(n)]:total[n][i]+=Fraction(c)
            payload={'target_weight':[power-page+1,power-page+1,page-1,page-1,page-1],
                     'complete_quotient_basis':basis,'complete_quotient_dimension':len(basis),
                     'ordered_target_words':len(ordered),'complete_inverse_parents':len(PARENTS),
                     'parent_inventory_sha256':inventory_hash,'processed_parent_count':result['range'][1],
                     'colours':{str(n):{'complete_first_trace':[str(c)for c in total[n]],
                                        'nonzero_coordinates':sum(bool(c)for c in total[n]),
                                        'nonzero_source_parents':hits[n]}for n in colours},
                     'source_generation':{k:source_record[k]for k in ('ancestor_charges','scalar_marker_monomials','flavour_raising_rank','generated_singlet_dimension','pfaffian_degree')},
                     'blocks':blocks,'workers':workers,
                     'complete':result['range'][1]==len(PARENTS),
                     'wall_seconds':time.monotonic()-started,'parent_cpu_seconds':time.process_time()-cpu,
                     'parent_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     'largest_worker_peak_rss_kib':max(row['worker_peak_rss_kib']for row in blocks),
                     'input_scope':'Only group, complete charges, native mathematical kernels and formula-generating algorithms; no answer artifact.',
                     'omission_theorem_used':False,
                     'scope':'Direct all-coordinate native first action; no flavour/dotted covariance of the chosen reversal primitive is assumed.'}
            out.write_text(json.dumps(payload,indent=2)+'\n')
            print('Processed',payload['processed_parent_count'],'of',len(PARENTS),'seconds',payload['wall_seconds'],flush=True)
    payload['child_user_seconds']=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
    payload['child_system_seconds']=resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime
    payload['wall_seconds']=time.monotonic()-started
    out.write_text(json.dumps(payload,indent=2)+'\n')
    print('Complete native full images:',{n:sum(bool(c)for c in total[n])for n in colours},flush=True)
    return payload


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drivers',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--colours',type=int,nargs='+',default=[11,14])
    parser.add_argument('--power',type=int,default=6)
    parser.add_argument('--page',type=int,default=3)
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    run(args.drivers,args.out,args.colours,args.power,args.page,args.workers)
