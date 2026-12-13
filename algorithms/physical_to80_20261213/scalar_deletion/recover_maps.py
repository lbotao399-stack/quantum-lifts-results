"""Recover the unique full simultaneous scalar-deletion coordinates."""
import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
spec=importlib.util.spec_from_file_location('map_rational_reconstruction',ROOT/'algorithms/f4_to80_20261213/reconstruct.py')
recovery=importlib.util.module_from_spec(spec);spec.loader.exec_module(recovery)

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--work',type=Path,required=True)
parser.add_argument('--count',type=int,required=True)
args=parser.parse_args()
primes=json.loads((args.work/'primes.json').read_text())[:args.count]
layout=json.loads((args.work/'coordinate-layout.json').read_text())
modulus=prod(primes);factors=[modulus//p*pow(modulus//p,-1,p) for p in primes]
records=[];hashes={};failed=[];maximum=[0,0]
for record in layout['records']:
    label=record['weight'];name='_'.join(map(str,label))+'.txt'
    width=record['simultaneous_intertwiner_columns'];rhs=record['source_scalar_columns'];modular=[]
    for prime in primes:
        path=args.work/('map'+str(prime))/name
        lines=path.read_text().splitlines();n,m,determinant,checked=map(int,lines[0].split())
        assert (n,m)==(width,rhs) and 0<determinant<prime and checked>0
        data=[list(map(int,line.split())) for line in lines[1:]]
        assert len(data)==width and all(len(row)==rhs for row in data)
        modular.append(data);hashes[str(path.relative_to(args.work))]=sha256(path.read_bytes()).hexdigest()
    coefficients=[]
    for row in range(width):
        values=[]
        for column in range(rhs):
            residue=sum(factor*data[row][column] for factor,data in zip(factors,modular))%modulus
            value=recovery.rational(residue,modulus)
            if value is None:
                failed.append({'weight':label,'row':row,'column':column});value=Fraction(0)
            maximum[0]=max(maximum[0],abs(value.numerator).bit_length())
            maximum[1]=max(maximum[1],value.denominator.bit_length())
            values.append(str(value))
        coefficients.append(values)
    records.append({'weight':label,'intertwiner_columns':width,'source_scalar_columns':rhs,'coefficients':coefficients})
result={'all_reconstructions_succeeded':not failed,'failed':failed,'primes':primes,
        'maximum_numerator_denominator_bits':maximum,'records':records,'modular_input_sha256':hashes,
        'layout_sha256':sha256((args.work/'coordinate-layout.json').read_bytes()).hexdigest(),
        'target_kernels_sha256':sha256((args.work/'target-kernels.json').read_bytes()).hexdigest(),
        'scope':'Unique simultaneous map coordinates; literal rational reconstruction of every raw coefficient is still required.'}
(args.work/'map-candidate.json').write_text(json.dumps(result,indent=2)+'\n')
if not failed:
    with (args.work/'map-rational.dat').open('w') as stream:
        print(len(records),file=stream)
        for record in records:
            print(*record['weight'],record['intertwiner_columns'],record['source_scalar_columns'],file=stream)
            for row in record['coefficients']:print(*row,file=stream)
print(json.dumps({'complete_types':len(records),'failed':len(failed),'largest_bits':maximum}))
if failed:raise SystemExit(2)
