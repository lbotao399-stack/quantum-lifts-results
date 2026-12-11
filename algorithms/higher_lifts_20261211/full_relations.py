"""All ordered coordinates of selected complete-presentation rows.

The output is a lossless exact coefficient vector on the entire native
ordered quotient. Full-rank claims require all56 rows or additional exact
all-coordinate identities for every remaining row.
"""
import argparse
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
import time

from commuting_transfer import CommutingTransfer
from ordered_basis import complete_ordered_basis
from relations import specifications

HERE=Path(__file__).resolve().parent


def run(indices,power,grade,out):
    wall,cpu=time.monotonic(),time.process_time()
    basis,dimension=complete_ordered_basis((power-grade,power-grade,grade,grade,grade))
    record={'status':'running','group':f'SO({power+2*grade+1})','power':power,
            'scalar_grade':grade,'dimension':dimension,'basis':basis,'rows':[],
            'full_first_image_decision':False,'higher_differential_decision':False}
    print(json.dumps({'basis_dimension':dimension,'cpu_seconds':time.process_time()-cpu}),flush=True)

    def save():
        record.update(wall_seconds=time.monotonic()-wall,cpu_seconds=time.process_time()-cpu,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        payload=json.dumps(record,separators=(',',':')).encode()+b'\n'
        temporary=out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(payload,mtime=0))
        temporary.replace(out)

    save()
    for index in indices:
        relation=CommutingTransfer(power,grade,specifications()[index])
        row={'index':index,'specification':specifications()[index],
             'Pfaffian_degree':relation.pf_degree,'coefficients':[]}
        record['rows'].append(row)
        for column,word in enumerate(basis):
            row['coefficients'].append(str(relation.commuting_coefficient(word)))
            if column%1000==0:
                print(json.dumps({'row':index,'completed':column+1,'cpu_seconds':time.process_time()-cpu}),flush=True)
            if column%10000==0:
                save()
        relation.clear()
        row['complete']=True
        row['coefficient_sha256']=sha256(json.dumps(row['coefficients'],separators=(',',':')).encode()).hexdigest()
        save()
    record['status']='complete_selected_full_coordinate_rows'
    record['code_sha256']={name:sha256((HERE/name).read_bytes()).hexdigest() for name in (
        'relations.py','commuting_transfer.py','ordered_basis.py','full_relations.py')}
    save()
    print(json.dumps({'status':record['status'],'dimension':dimension,'rows':indices,
                      'cpu_seconds':record['cpu_seconds'],'wall_seconds':record['wall_seconds']}),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power',type=int,default=10)
    parser.add_argument('--scalar-grade',type=int,default=4)
    parser.add_argument('--rows',type=int,nargs='+',required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run(args.rows,args.power,args.scalar_grade,args.out)
