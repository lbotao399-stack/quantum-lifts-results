"""Export all simultaneous scalar-deletion coupling coordinates."""
import argparse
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
    args=parser.parse_args()
    prep=load('scalar_coordinate_rank',HERE.parent/'ghost_deletion/prepare.py')
    native=load('scalar_coordinate_colour',ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py')
    plan=json.loads((args.work/'plan.json').read_text())
    targets=json.loads((args.work/'target-kernels.json').read_text());assert targets['passed']
    target={tuple(r['weight']):r for r in targets['records']}
    reverse,signs=zip(*[(i,-int(v)) for i,v in native.c.data['longest_weyl']])
    casimir=list(map(int,(args.work/'casimir.dat').read_text().split()))[:16]
    height=[sum(casimir[4*i:4*i+4]) for i in range(4)]
    with (args.work/'target-rational.dat').open('w') as out:
        print(len(target),file=out)
        for label,r in target.items():
            print(*label,r['dimension'],len(r['seed_rows']),file=out)
            print(*r['pivot_masks'],file=out)
            for mask,row in r['seed_rows'].items():print(mask,*row,file=out)
    controls=[]
    with (args.work/'couplings.dat').open('w') as out:
        print(len(plan['source_records']),file=out)
        for r in plan['source_records']:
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
            coupling.sort(key=lambda x:(sum(a*b for a,b in zip(height,x['output_weight'])),tuple(x['output_weight'])),reverse=True)
            width=sum(x['dimension']*target[tuple(x['output_weight'])]['dimension'] for x in coupling)
            print(*r['weight'],len(coupling),width,file=out)
            offset=0
            for item in coupling:
                item['offset']=offset
                item['target_dimension']=target[tuple(item['output_weight'])]['dimension']
                offset+=item['dimension']*item['target_dimension']
                print(*item['output_weight'],item['dimension'],file=out)
                print(*item['selected_adjoint_rows'],file=out)
                print(len(item['seed_rows']),file=out)
                for index,row in item['seed_rows'].items():print(index,*row,file=out)
            controls.append({'weight':r['weight'],'simultaneous_intertwiner_columns':width,
                             'source_scalar_columns':r['source_scalar_columns'],'couplings':coupling})
    (args.work/'coordinate-layout.json').write_text(json.dumps({'records':controls,
        'square_types':plan['square_types'],'row_encoding':'offset + coupling_copy * target_dimension + target_column',
        'source_column_order':'Unchanged scalar-kernels.json pivot-column order.'},indent=2)+'\n')
    print(json.dumps({'types':len(controls),'complete_columns':sum(r['simultaneous_intertwiner_columns'] for r in controls),
                      'largest_square':max(r['simultaneous_intertwiner_columns'] for r in controls)}))


if __name__=='__main__':main()
