"""Prepare the complete simultaneous native ghost-deletion intertwiner problem."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from math import lcm
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module

def kernel(matrix,n):
    rows=[[Fraction(x) for x in row] for row in matrix]
    pivots=[];at=0
    for column in range(n):
        choice=next((i for i in range(at,len(rows)) if rows[i][column]),None)
        if choice is None:continue
        rows[at],rows[choice]=rows[choice],rows[at]
        scale=rows[at][column];rows[at]=[v/scale for v in rows[at]]
        for i in range(len(rows)):
            if i!=at and rows[i][column]:
                scale=rows[i][column];rows[i]=[a-scale*b for a,b in zip(rows[i],rows[at])]
        pivots.append(column);at+=1
    result=[]
    for column in range(n):
        if column in pivots:continue
        vector=[Fraction(i==column) for i in range(n)]
        for i,pivot in enumerate(pivots):vector[pivot]=-rows[i][column]
        denominator=lcm(*(v.denominator for v in vector))
        result.append([int(v*denominator) for v in vector])
    for row in matrix:
        for vector in result:assert sum(a*b for a,b in zip(row,vector))==0
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ghost-work',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    original=ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py'
    native=load('deletion_native_input',original);c=native.c
    source_path=args.ghost_work/'exact-kernels.json'
    source=json.loads(source_path.read_text())
    assert source['all_rational_reconstructions_succeeded'] and not source['unreconstructed']
    assert len(source['records'])==190
    assert sum(r['kernel_dim']*r['scalar_copies'] for r in source['records'])==30112
    weights=native.weights

    def adjoint_power(colour,root,power):
        result={colour:1}
        for _ in range(power):
            out=Counter()
            for i,value in result.items():
                for j,coefficient in c.br[root][i].items():out[j]+=value*coefficient
            result={j:value for j,value in out.items() if value}
        return result

    plans=[];target=set()
    for record in source['records']:
        label=tuple(record['weight']);couplings=[]
        if record['kernel_dim']:
            candidates=sorted({native.add(label,w) for w in weights if min(native.add(label,w))>=0})
            for output in candidates:
                colours=[i for i,w in enumerate(weights) if native.add(label,w)==output]
                rows={}
                for column,i in enumerate(colours):
                    for simple,root in enumerate(c.data['raising']):
                        for j,value in adjoint_power(i,root,label[simple]+1).items():
                            rows.setdefault((simple,j),[0]*len(colours))[column]+=value
                columns=kernel(list(rows.values()),len(colours))
                entries={str(i):[v[k] for v in columns] for k,i in enumerate(colours)}
                couplings.append({'output_weight':list(output),'dimension':len(columns),'seed_rows':entries})
                if columns:target.add(output)
        plans.append({'weight':list(label),'source_ghost_columns':record['kernel_dim'],
                      'scalar_copies':record['scalar_copies'],'adjoint_couplings':couplings})
    target=sorted(target)
    (args.out/'colour.dat').write_bytes((args.ghost_work/'colour.dat').read_bytes())
    basis=[native.coords(tuple(int(i==j) for i in range(4))) for j in range(4)]
    inverse=native.invert(basis)
    with (args.out/'casimir.dat').open('w') as stream:
        print(*[native.integer(2*sum(a[i]*b[j]*c.inverse[i,j] for i in range(4) for j in range(4)))
                for a in inverse for b in inverse],file=stream)
        for i,value in c.data['longest_weyl']:print(i,-int(value),file=stream)
    with (args.out/'target-types.dat').open('w') as stream:
        print(len(target),file=stream)
        for label in target:print(*label,file=stream)
    receipt={'source_sha256':sha256(source_path.read_bytes()).hexdigest(),
             'source_records':plans,'target_weights':[list(w) for w in target],
             'target_first_factor':[0,0,2,0],'target_second_factor':[0,0,2,1],
             'source_types':len(plans),'active_source_types':sum(r['source_ghost_columns']>0 for r in plans),
             'nonzero_adjoint_couplings':sum(v['dimension']>0 for r in plans for v in r['adjoint_couplings']),
             'total_adjoint_coupling_copies':sum(v['dimension'] for r in plans for v in r['adjoint_couplings']),
             'method':'Complete adjoint tensor-product highest presentations; all output types retained in one literal coordinate system.',
             'score_claim':0}
    (args.out/'plan.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:receipt[k] for k in ('source_types','active_source_types','nonzero_adjoint_couplings','total_adjoint_coupling_copies')}))
    print('target_types',len(target))

if __name__=='__main__':main()
