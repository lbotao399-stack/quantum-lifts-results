"""Export fixed complete rational coordinates for every modular map run."""
import argparse
from fractions import Fraction
import importlib.util
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--ghost-work',type=Path,required=True)
    args=parser.parse_args()
    prep=load('deletion_preparation',HERE/'prepare.py')
    native=load('deletion_colour_export',ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py')
    plan=json.loads((args.work/'plan.json').read_text())
    targets=json.loads((args.work/'target-kernels.json').read_text());assert targets['passed']
    sources=json.loads((args.ghost_work/'exact-kernels.json').read_text())
    source={tuple(r['weight']):r for r in sources['records']}
    target={tuple(r['weight']):r for r in targets['records']}
    reverse,signs=zip(*[(i,-int(v)) for i,v in native.c.data['longest_weyl']])
    casimir_coefficients=list(map(int,(args.work/'casimir.dat').read_text().split()))[:16]
    height=[sum(casimir_coefficients[4*i:4*i+4]) for i in range(4)]
    controls=[]
    with (args.work/'target-rational.dat').open('w') as out:
        print(len(target),file=out)
        for label,r in target.items():
            print(*label,r['dimension'],len(r['seed_rows']),file=out)
            print(*r['pivot_masks'],file=out)
            for mask,row in r['seed_rows'].items():print(mask,*row,file=out)
    active=[r for r in plan['source_records'] if r['source_ghost_columns']]
    with (args.work/'source-rational.dat').open('w') as out:
        print(len(active),file=out)
        for r in active:
            s=source[tuple(r['weight'])]
            print(*r['weight'],s['kernel_dim'],len(s['seed_rows']),file=out)
            for mask,row in s['seed_rows'].items():print(mask,*row,file=out)
    with (args.work/'couplings.dat').open('w') as out:
        print(len(active),file=out)
        for r in active:
            coupling=[]
            for item in r['adjoint_couplings']:
                d=item['dimension']
                if not d or not target[tuple(item['output_weight'])]['dimension']:continue
                rows=[];indices=[];rank=0
                for i in range(52):
                    row=[sum(native.c.metric.get((i,reverse[int(j)]),0)*signs[int(j)]*values[k]
                             for j,values in item['seed_rows'].items()) for k in range(d)]
                    newrank=d-len(prep.kernel(rows+[row],d))
                    if newrank>rank:rows.append(row);indices.append(i);rank=newrank
                    if rank==d:break
                assert rank==d
                item=dict(item);item['selected_adjoint_rows']=indices;coupling.append(item)
            coupling.sort(key=lambda item:(sum(a*b for a,b in zip(height,item['output_weight'])),
                                           tuple(item['output_weight'])),reverse=True)
            width=sum(x['dimension']*target[tuple(x['output_weight'])]['dimension'] for x in coupling)
            print(*r['weight'],len(coupling),width,file=out)
            for item in coupling:
                print(*item['output_weight'],item['dimension'],file=out)
                print(*item['selected_adjoint_rows'],file=out)
                print(len(item['seed_rows']),file=out)
                for index,row in item['seed_rows'].items():print(index,*row,file=out)
            controls.append({'weight':r['weight'],'simultaneous_intertwiner_columns':width,
                             'source_ghost_columns':r['source_ghost_columns'],
                             'couplings':coupling})
    (args.work/'coordinate-layout.json').write_text(json.dumps({'records':controls,
         'method':'One complete square coordinate matrix across all nonzero target types; the full raw array is checked after solving.'},indent=2)+'\n')
    print('active',len(active),'complete_intertwiner_columns',sum(r['simultaneous_intertwiner_columns'] for r in controls),
          'largest_square',max(r['simultaneous_intertwiner_columns'] for r in controls))

if __name__=='__main__':main()
