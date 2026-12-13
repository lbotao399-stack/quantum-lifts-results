"""Recover all 202 scalar columns; exact verification remains mandatory."""
import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('scalar_reconstruction_arithmetic',HERE.parent/'reconstruct.py')
arithmetic = importlib.util.module_from_spec(spec)
spec.loader.exec_module(arithmetic)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--primes',type=int,nargs='+',required=True)
    args = parser.parse_args()
    preparation = json.loads((args.work/'scalar-preparation.json').read_text())
    modulus = prod(args.primes)
    factors = [modulus//p*pow(modulus//p,-1,p) for p in args.primes]
    records, failed, hashes = [], [], {}
    maximum = [0,0]
    for item in preparation['scalar_types']:
        name = '_'.join(map(str,item['weight']))+'.txt'
        columns, pivots, expected = [], None, None
        for prime in args.primes:
            path = args.work/('seed'+str(prime))/name
            lines = path.read_text().splitlines()
            dim, original, copies = map(int,lines[0].split())
            assert dim == copies == item['copies']
            rows = {}
            for line in lines[1:]:
                mask,*values = map(int,line.split())
                assert mask not in rows and 0<=mask>>52<5
                assert (mask&((1<<52)-1)).bit_count()==3 and len(values)==dim
                rows[mask]=values
            if expected is None:
                expected = (dim,original,copies)
            assert expected == (dim,original,copies)
            keys, normalized = arithmetic.normalize(prime,dim,rows,pivots)
            if pivots is None:
                pivots = keys
            assert pivots == keys
            columns.append(normalized)
            hashes[str(path.relative_to(args.work))]=sha256(path.read_bytes()).hexdigest()
        exact = {}
        for mask in sorted(set().union(*columns)):
            values = []
            for j in range(dim):
                residue = sum(factor*column.get(mask,[0]*dim)[j]
                              for factor,column in zip(factors,columns))%modulus
                value = arithmetic.rational(residue,modulus)
                if value is None:
                    failed.append([item['weight'],str(mask),j])
                    value = Fraction(0)
                maximum[0]=max(maximum[0],abs(value.numerator).bit_length())
                maximum[1]=max(maximum[1],value.denominator.bit_length())
                values.append(str(value))
            exact[str(mask)]=values
        records.append({'weight':item['weight'],'scalar_copies':copies,
                        'unconstrained_tensor_multiplicity':original,
                        'pivot_masks':list(map(str,pivots)),'seed_rows':exact})
    answer={'primes':args.primes,'records':records,'modular_input_sha256':hashes,
            'all_reconstructions_succeeded':not failed,'unreconstructed':failed,
            'maximum_numerator_denominator_bits':maximum,'cube_types':preparation['cube_types'],
            'lowest_cube_vectors':preparation['lowest_cube_vectors'],
            'frame_sha256':preparation['frame_sha256'],
            'scope':'Candidate complete scalar kernels; all exact equations still require literal rational verification.'}
    (args.work/'scalar-kernels.json').write_text(json.dumps(answer,indent=2)+'\n')
    with (args.work/'scalar-exact.dat').open('w') as stream:
        print(len(records),file=stream)
        for row in records:
            print(*row['weight'],row['scalar_copies'],len(row['seed_rows']),file=stream)
            print(*row['pivot_masks'],file=stream)
            for mask,values in row['seed_rows'].items():
                print(mask,*values,file=stream)
    print(json.dumps({'types':len(records),'scalar_columns':sum(x['scalar_copies'] for x in records),
                      'failures':len(failed),'maximum_bits':maximum}))
    if failed:
        raise SystemExit(2)


if __name__=='__main__':
    main()
