"""Native coefficient reconstruction of the original SO19 first image.

Each requested coordinate includes every ordered trace representative,
every inverse orthogonal-Fierz parent and the tensor-natural odd-trace
primitive. A partial coordinate list is explicitly not a quotient decision.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import argparse
import json
from pathlib import Path
import resource
import sys
import time

from relations import HERE
from ordered_basis import complete_ordered_basis
from cyclic_relations import CyclicDressedRelation
from orthogonal_glueball_first_pair import PfaffianCoefficient,PHI,GHOSTS
from orthogonal_glueball_adjoint_replay import parents
from rank_four_lowered_replay import Q1d_multi,terminal
sys.path.insert(0,str(HERE.parent/'native_solver_20261204'))
from so11_algebra import natural_leading_terms
from linear import ordered_words


def run(columns,out):
    wall,cpu=time.monotonic(),time.process_time()
    basis,dimension=complete_ordered_basis((6,6,4,4,4))
    ordered=ordered_words(basis,columns)
    incoming=parents(ordered)
    print(json.dumps({'target_coordinates':columns,'ordered_representatives':len(ordered),
                      'inverse_parents':len(incoming)}),flush=True)
    relation=CyclicDressedRelation(8,dict(pattern=(),indices=(),plus=(0,1,2),minus=(0,1,2)))
    relation.project=PfaffianCoefficient(5,2)
    relation.pf_degree=23
    relation.letters=25
    positions={basis[index]:index for index in columns}
    values=Counter()
    hits=0
    digest=sha256()
    record={'status':'running','source_parameters':{'N':19,'p':10,'r':5},
            'full_ordered_dimension':dimension,'coordinates':columns,
            'basis_words':[basis[index] for index in columns],
            'ordered_representative_count':len(ordered),'inverse_parent_count':len(incoming),
            'all_homotopy_presentations':'Native tensor-natural odd reversal primitive, all odd-factor and stabilizer multiplicities.',
            'complete_first_image_decision':False,'higher_differential_decision':False}

    def save():
        record.update(values=[str(values[index]) for index in columns],nonzero_source_parent_count=hits,
                      contraction_sha256=digest.hexdigest(),cpu_seconds=time.process_time()-cpu,
                      wall_seconds=time.monotonic()-wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        out.write_text(json.dumps(record,indent=2)+'\n')

    save()
    for count,parent in enumerate(incoming):
        image=Counter()
        for raw,coefficient in Q1d_multi(parent,19,'SO_odd').items():
            sign,word=terminal(raw)
            if sign and word in positions:
                image[positions[word]]+=sign*coefficient
        image={index:value for index,value in image.items() if value}
        if image:
            source=Fraction()
            for word,coefficient in natural_leading_terms(parent).items():
                encoded=tuple(tuple((PHI+GHOSTS).index(letter) for letter in trace) for trace in word)
                source+=coefficient*relation.coefficient(encoded)
            if source:
                hits+=1
                for index,coefficient in image.items():
                    values[index]+=source*coefficient
                digest.update(json.dumps([parent,str(source),[[index,str(value)] for index,value in sorted(image.items())]],separators=(',',':')).encode()+b'\n')
        if count%20==0:
            record['completed_parent_count']=count+1
            save()
            print(json.dumps({'parents':count+1,'values':record['values'],'cpu_seconds':record['cpu_seconds']}),flush=True)
    relation.clear()
    record.update(status='complete_requested_native_coordinates',completed_parent_count=len(incoming),
                  code_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    save()
    return record


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--columns',type=int,nargs='+',default=[0,1,2])
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run(args.columns,args.out)
