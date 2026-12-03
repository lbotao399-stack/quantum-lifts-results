"""Regenerate a complete first image through its complete symmetry block.

The full 257-coordinate stable quotient is retained.  All simple raising
matrices are generated and their exact joint kernel is computed.  Ten
independent coordinate evaluations then determine the entire invariant
image.  No archived source, first image, rank, or chosen probe is an input.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
import sys
import time
import resource

from first_image_slope import words


def canonical_weights(raw):
    if any((g[0]+g[1])%2 and raw.count(g)>1 for g in raw):
        return 0,()
    order=sorted(range(len(raw)),key=lambda i:(sum(raw[i]),raw[i]))
    odd=[i for i in order if (raw[i][0]+raw[i][1])%2]
    sign=(-1)**sum(i>j for k,i in enumerate(odd) for j in odd[k+1:])
    return sign,tuple(raw[i] for i in order)


def raising_matrix(basis,weight):
    rows=[]
    inventories=[]
    for lower,upper in ((1,0),(3,2),(4,3)):
        target=list(weight);target[lower]-=1;target[upper]+=1
        target=tuple(target)
        target_basis=words(target)
        index={word:i for i,word in enumerate(target_basis)}
        block=[[0]*len(basis) for _ in target_basis]
        for j,word in enumerate(basis):
            for k,trace in enumerate(word):
                coefficient=trace[lower]
                if not coefficient or (upper<2 and trace[upper]):
                    continue
                changed=list(trace);changed[lower]-=1;changed[upper]+=1
                raw=list(word);raw[k]=tuple(changed)
                sign,result=canonical_weights(raw)
                if sign:
                    block[index[result]][j]+=sign*coefficient
        rows.extend(block)
        inventories.append({'replace':[lower,upper],'target_weight':target,'target_dimension':len(target_basis)})
    return rows,inventories


def run(drivers, colours, out, target=(6,6,0,0,0), page=3):
    if not __debug__:
        raise SystemExit('Assertions are required.')
    started=time.monotonic();cpu=time.process_time()
    sys.path.insert(0,str(Path(drivers).resolve()))
    from flint import fmpq_mat
    import orthogonal_glueball_adjoint_replay as adjoint
    from orthogonal_glueball_first_pair import GHOSTS,PHI,orientations
    from mixed_incoming import so_canon
    from rank_four_lowered_replay import Q1d_multi,terminal
    from source_projector_native import generate,ordered_source
    source_record=generate(list(target),page,min(colours))
    assert source_record['generated_singlet_dimension']==1
    ancestor=source_record['ancestor_charges']
    weight=tuple([ancestor[0]+1,ancestor[1]+1]+[n-1 for n in ancestor[2:]])
    basis=words(weight)
    rows,inventory=raising_matrix(basis,weight)
    matrix=fmpq_mat(rows)
    reduced,rank=matrix.rref()
    pivots=[next(j for j in range(reduced.ncols()) if reduced[i,j]) for i in range(rank)]
    free=[j for j in range(len(basis)) if j not in pivots]
    kernel=fmpq_mat(len(basis),len(free))
    for k,j in enumerate(free):
        kernel[j,k]=1
        for i,p in enumerate(pivots):
            kernel[p,k]=-reduced[i,j]
    assert matrix*kernel==fmpq_mat(len(rows),len(free))

    @lru_cache(None)
    def trace_choices(weight):
        return orientations(tuple(letter for letter,n in zip(GHOSTS+PHI,weight) for _ in range(n)))

    costs=[]
    for i,word in enumerate(basis):
        count=1
        for trace in word:count*=len(trace_choices(trace))
        costs.append((count,i))
    selected=[];probes=[]
    for cost,i in sorted(costs):
        row=[kernel[i,j] for j in range(kernel.ncols())]
        if not any(row):continue
        if fmpq_mat(probes+[row]).rank()>len(probes):
            probes.append(row);selected.append(i)
            if len(selected)==len(free):break
    assert len(selected)==len(free)
    probe_matrix=fmpq_mat(probes)
    ordered=set()
    for i in selected:
        for raw in product(*(trace_choices(g) for g in basis[i])):
            sign,w=so_canon(raw)
            if sign:
                check,word=terminal(w)
                assert check and word==basis[i]
                ordered.add(w)
    parents=adjoint.parents(ordered)
    print('Full quotient / symmetry rank / kernel:',len(basis),rank,len(free),flush=True)
    print('Automatically selected probes:',selected,flush=True)
    print('Ordered target words / complete parents:',len(ordered),len(parents),flush=True)
    positions={basis[i]:j for j,i in enumerate(selected)}
    values={n:[Fraction() for _ in selected] for n in colours}
    relation=ordered_source(source_record)

    @lru_cache(None)
    def coefficient(word):
        return relation.coefficient(word)

    active=0
    for parent_index,parent in enumerate(parents):
        images={}
        for n in colours:
            projected=Counter()
            for raw,c in Q1d_multi(parent,n,'SO_odd').items():
                sign,word=terminal(raw)
                if sign and word in positions:
                    projected[positions[word]]+=sign*c
            images[n]={i:c for i,c in projected.items() if c}
        if any(images.values()):
            source=sum(c*coefficient(word) for word,c in adjoint.leading_terms(parent).items())
            if source:
                active+=1
                for n,projected in images.items():
                    for i,c in projected.items():values[n][i]+=source*c
        if parent_index%100==0:
            print('Processed',parent_index,'of',len(parents),flush=True)
    result={}
    for n,coordinates in values.items():
        solved=probe_matrix.solve(fmpq_mat([[str(x)] for x in coordinates]))
        complete=kernel*solved
        assert matrix*complete==fmpq_mat(len(rows),1)
        result[str(n)]={'selected_values':[str(x) for x in coordinates],
                        'complete_first_trace':[str(complete[i,0]) for i in range(len(basis))],
                        'nonzero_coordinates':sum(bool(complete[i,0]) for i in range(len(basis)))}
    payload={'weight':weight,'complete_quotient_basis':basis,'complete_quotient_dimension':len(basis),
             'raising_inventory':inventory,'raising_rank':rank,'singlet_dimension':len(free),
             'raising_matrix':rows,'kernel':[[str(kernel[i,j]) for j in range(kernel.ncols())] for i in range(kernel.nrows())],
             'selected_coordinates':selected,'probe_matrix':[[str(x) for x in row] for row in probes],
             'ordered_target_words':len(ordered),'complete_inverse_parents':len(parents),
             'nonzero_source_parents':active,'source_oracle_queries':coefficient.cache_info().currsize,
             'colours':result,'wall_seconds':time.monotonic()-started,'cpu_seconds':time.process_time()-cpu,
             'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
             'input_scope':'Native mathematical source formula and complete group/charge spaces; no archived answer coordinates or source vector.',
             'complete':True}
    Path(out).write_text(json.dumps(payload,indent=2)+'\n')
    print('Complete native first images:',{n:r['nonzero_coordinates'] for n,r in result.items()},flush=True)
    return payload


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drivers',type=Path,required=True)
    parser.add_argument('--colours',type=int,nargs='+',default=[11,14])
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--target',default='[6,6,0,0,0]')
    parser.add_argument('--page',type=int,default=3)
    args=parser.parse_args()
    run(args.drivers,args.colours,args.out,json.loads(args.target),args.page)


if __name__=='__main__':
    main()
