"""Recover rational native seeds from modular full-equation kernels.

The result remains provisional until all rational equations and independence
checks pass. Two agreeing modular dimensions alone never prove exactness.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
import json
from pathlib import Path

def read(path):
    lines=path.read_text().splitlines()
    dim, original, copies=map(int,lines[0].split())
    rows={}
    for line in lines[1:]:
        mask,*values=map(int,line.split())
        assert mask not in rows and mask.bit_count()==4 and len(values)==dim
        rows[mask]=values
    return dim,original,copies,rows

def normalize(prime,dim,rows,fixed=None):
    if not dim:return [],{}
    echelon={};chosen=[]
    for mask in (sorted(rows) if fixed is None else fixed):
        row=rows.get(mask,[0]*dim)+[int(i==len(echelon)) for i in range(dim)]
        for pivot,prior in sorted(echelon.items()):
            coefficient=row[pivot]
            row=[(a-coefficient*b)%prime for a,b in zip(row,prior)]
        if not any(row[:dim]):continue
        pivot=next(i for i,value in enumerate(row[:dim]) if value)
        inverse=pow(row[pivot],-1,prime)
        row=[value*inverse%prime for value in row]
        echelon={i:[(a-prior[pivot]*b)%prime for a,b in zip(prior,row)]
                 for i,prior in echelon.items()}
        echelon[pivot]=row;chosen.append(mask)
        if len(echelon)==dim:break
    assert len(echelon)==dim
    inverse_columns=[[echelon[i][dim+j] for i in range(dim)] for j in range(dim)]
    normalized={mask:[sum(a*b for a,b in zip(row,column))%prime
                      for column in inverse_columns] for mask,row in rows.items()}
    for i,mask in enumerate(chosen):
        assert normalized[mask]==[int(i==j) for j in range(dim)]
    return chosen,normalized

def rational(residue,modulus):
    bound=isqrt(modulus//2)
    a,b=modulus,residue
    c,d=0,1
    while abs(b)>bound:
        quotient=a//b
        a,b=b,a-quotient*b
        c,d=d,c-quotient*d
    if not d or abs(d)>bound or gcd(b,d)!=1 or gcd(d,modulus)!=1:
        return None
    answer=Fraction(b,d)
    assert (answer.numerator-residue*answer.denominator)%modulus==0
    return answer

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--primes',type=int,nargs='+',required=True)
    args=parser.parse_args()
    assert len(args.primes)>=2 and len(set(args.primes))==len(args.primes)
    preparation=json.loads((args.work/'preparation.json').read_text())
    modulus=prod(args.primes)
    factors=[modulus//p*pow(modulus//p,-1,p) for p in args.primes]
    records=[];failed=[];hashes={};maximum=[0,0]
    for item in preparation['scalar_types']:
        label=item['weight'];name='_'.join(map(str,label))+'.txt'
        columns=[];pivots=None;expected=None
        for p in args.primes:
            path=args.work/('seed'+str(p))/name
            dim,original,copies,rows=read(path)
            assert copies==item['scalar_copies']
            if expected is None:expected=(dim,original,copies)
            assert expected==(dim,original,copies)
            keys,normalized=normalize(p,dim,rows,pivots)
            if pivots is None:pivots=keys
            assert keys==pivots
            columns.append(normalized)
            hashes[str(path.relative_to(args.work))]=sha256(path.read_bytes()).hexdigest()
        exact={}
        for mask in sorted(set().union(*columns)):
            values=[]
            for j in range(dim):
                residue=sum(factor*part.get(mask,[0]*dim)[j]
                            for factor,part in zip(factors,columns))%modulus
                value=rational(residue,modulus)
                if value is None:
                    failed.append({'weight':label,'mask':str(mask),'column':j})
                    value=Fraction(0)
                maximum[0]=max(maximum[0],abs(value.numerator).bit_length())
                maximum[1]=max(maximum[1],value.denominator.bit_length())
                values.append(str(value))
            exact[str(mask)]=values
        records.append({'weight':label,'scalar_copies':copies,'kernel_dim':dim,
                        'unconstrained_tensor_multiplicity':original,
                        'pivot_masks':list(map(str,pivots)),'seed_rows':exact})
    receipt={'primes':args.primes,'modulus':str(modulus),'records':records,
             'all_rational_reconstructions_succeeded':not failed,
             'unreconstructed':failed,'maximum_numerator_denominator_bits':maximum,
             'paired_kernel_dimension_candidate':sum(r['scalar_copies']*r['kernel_dim'] for r in records),
             'modular_input_sha256':hashes,
             'scope':'Candidate rational kernels, requiring independent full native equation and independence checks.'}
    (args.work/'exact-kernels.json').write_text(json.dumps(receipt,indent=2)+'\n')
    with (args.work/'exact-seeds.txt').open('w') as stream:
        print(len(records),file=stream)
        for r in records:
            print(*r['weight'],r['kernel_dim'],r['scalar_copies'],len(r['seed_rows']),file=stream)
            print(*r['pivot_masks'],file=stream)
            for mask,row in r['seed_rows'].items():print(mask,*row,file=stream)
    print(json.dumps({'types':len(records),'nonzero_types':sum(r['kernel_dim']>0 for r in records),
                      'paired_candidate':receipt['paired_kernel_dimension_candidate'],
                      'failed_reconstructions':len(failed),'largest_bits':maximum,
                      'json_bytes':(args.work/'exact-kernels.json').stat().st_size}))
    if failed:raise SystemExit(2)

if __name__=='__main__':main()
