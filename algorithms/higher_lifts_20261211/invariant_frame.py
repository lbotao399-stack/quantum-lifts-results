"""Complete rational flavour-singlet frame of the full ordered weight.

Each trace-factor signature is preserved by both scalar raising operators.
The exact kernel is constructed separately on every such block. Six Weyl
character coefficients independently determine its expected dimension;
explicit rational kernel columns and nonzero modular minors certify it.
No representation idempotent is formed or applied.
"""
from collections import Counter,defaultdict
from fractions import Fraction
from math import isqrt
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import resource
import time

from flint import fmpq_mat,nmod_mat
from ordered_basis import complete_ordered_basis,key

HERE=Path(__file__).resolve().parent
PRIME=1000003


def signature(word):
    return tuple(sorted((sum(trace[2:]),sum(trace[:2])) for trace in word))


def canonical(word):
    odd=[key(trace) for trace in word if sum(trace[:2])%2]
    if len(set(odd))!=len(odd):
        return 0,()
    phase=(-1)**sum(a>b for index,a in enumerate(odd) for b in odd[index+1:])
    return phase,tuple(sorted(word,key=key))


def raising_columns(basis,source,target):
    answers=[]
    for word in basis:
        result=Counter()
        for slot,trace in enumerate(word):
            if not trace[source]:
                continue
            changed=list(trace)
            changed[source]-=1
            changed[target]+=1
            phase,following=canonical(word[:slot]+(tuple(changed),)+word[slot+1:])
            if phase:
                result[following]+=phase*trace[source]
        answers.append({word:value for word,value in result.items() if value})
    return answers


def matrices(block):
    rows=[]
    descriptions=[]
    for source,target in ((3,2),(4,3)):
        columns=raising_columns(block,source,target)
        output=sorted(set().union(*(set(column) for column in columns)),
                      key=lambda word:tuple(map(key,word)))
        positions={word:index for index,word in enumerate(output)}
        matrix=[[0]*len(block) for _ in output]
        for col,values in enumerate(columns):
            for word,value in values.items():
                matrix[positions[word]][col]=value
        rows.extend(matrix)
        descriptions.append({'source_slot':source,'target_slot':target,
                             'output_dimension':len(output)})
    return rows,descriptions


def pivots(reduced,rank):
    return [next(j for j in range(reduced.ncols()) if reduced[i,j]) for i in range(rank)]



def reconstruct(residue, prime):
    residue = int(residue) % prime
    if not residue:
        return Fraction()
    bound = isqrt(prime // 2)
    previous, current = prime, residue
    previous_denominator, denominator = 0, 1
    while abs(current) > bound:
        quotient = previous // current
        previous, current = current, previous - quotient * current
        previous_denominator, denominator = denominator, previous_denominator - quotient * denominator
    if not denominator or abs(denominator) > bound:
        raise ArithmeticError('Rational reconstruction requires a larger prime.')
    value = Fraction(current, denominator)
    if (value.numerator - residue * value.denominator) % prime:
        raise ArithmeticError('Invalid rational reconstruction.')
    return value


def exact_kernel(rows, reduced, rank, width, prime):
    pivot_columns = pivots(reduced, rank) if rows else []
    free = [index for index in range(width) if index not in pivot_columns]
    sparse_rows = [[(index, value) for index, value in enumerate(row) if value] for row in rows]
    kernel = []
    for free_index in free:
        values = {free_index: Fraction(1)}
        if rows:
            for index, pivot in enumerate(pivot_columns):
                coefficient = -int(reduced[index, free_index]) % prime
                if coefficient:
                    values[pivot] = reconstruct(coefficient, prime)
            if not all(sum(value * values.get(index, 0) for index, value in row) == 0 for row in sparse_rows):
                raise ArithmeticError('Reconstructed vector fails an exact native raising equation.')
        kernel.append(values)
    return free, kernel


def counts(weight):
    shifts=((0,0,0,1),(1,-1,0,-1),(0,1,-1,-1),
            (2,-1,-1,1),(1,1,-2,1),(2,0,-2,-1))
    total=Counter()
    tables=[]
    for first,second,third,phase in shifts:
        shifted=weight[:2]+tuple(weight[i+2]+step for i,step in enumerate((first,second,third)))
        basis,dimension=complete_ordered_basis(shifted)
        table=Counter(signature(word) for word in basis)
        for pattern,value in table.items():
            total[pattern]+=phase*value
        tables.append({'weight':shifted,'phase':phase,'dimension':dimension,
                       'by_signature':[[pattern,value] for pattern,value in sorted(table.items())]})
        print(json.dumps({'character_weight':shifted,'dimension':dimension}),flush=True)
    assert all(value>=0 for value in total.values()),'Invalid singlet dimension.'
    return total,tables


def run(power,grade,out,maximum_blocks=None):
    wall,cpu=time.monotonic(),time.process_time()
    weight=(power-grade,power-grade,grade,grade,grade)
    expected,tables=counts(weight)
    basis,dimension=complete_ordered_basis(weight)
    grouped=defaultdict(list)
    for index,word in enumerate(basis):
        grouped[signature(word)].append(index)
    order=sorted(grouped,key=lambda pattern:(-len(grouped[pattern]),pattern))
    record={'status':'running','native_weight_dotted_first':weight,'complete_dimension':dimension,
            'full_basis':basis,'character_tables':tables,'expected_flavour_singlet_dimension':sum(expected.values()),
            'signature_count':len(grouped),'blocks':[],'frame_coordinates':[],
            'field_for_rank_minors':PRIME,'dotted_components':'All balanced dotted components retained.',
            'is_projection':False}

    def save():
        record.update(cpu_seconds=time.process_time()-cpu,wall_seconds=time.monotonic()-wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        payload=json.dumps(record,separators=(',',':')).encode()+b'\n'
        temporary=out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(payload,mtime=0))
        temporary.replace(out)

    save()
    for count,pattern in enumerate(order):
        if maximum_blocks is not None and count>=maximum_blocks:
            break
        indices=grouped[pattern]
        block=tuple(basis[index] for index in indices)
        rows,description=matrices(block)
        expected_dimension=expected.get(pattern,0)
        if rows:
            modular=nmod_mat(rows,PRIME)
            modular_reduced,rank=modular.rref()
        else:
            rank=0
        assert rank==len(block)-expected_dimension,(pattern,len(block),rank,expected_dimension)
        certificate={'signature':pattern,'input_indices':indices,'input_dimension':len(block),
                     'raising_outputs':description,'rank_mod_prime':rank,
                     'expected_kernel_dimension':expected_dimension,'kernel':[],
                     'free_coordinates':[]}
        if expected_dimension:
            used_prime = PRIME
            try:
                free, kernel = exact_kernel(rows, modular_reduced if rows else None, rank, len(block), used_prime)
            except ArithmeticError:
                used_prime = 2305843009213693951
                large_reduced, large_rank = nmod_mat(rows, used_prime).rref()
                assert large_rank == rank
                free, kernel = exact_kernel(rows, large_reduced, rank, len(block), used_prime)
            certificate['reconstruction_prime'] = used_prime
            assert len(free)==expected_dimension
            for free_index, values in zip(free, kernel):
                certificate['kernel'].append([[indices[index],str(value)] for index,value in sorted(values.items())])
                certificate['free_coordinates'].append(indices[free_index])
            record['frame_coordinates'].extend(certificate['free_coordinates'])
        record['blocks'].append(certificate)
        save()
        print(json.dumps({'block':count,'dimension':len(block),'kernel_dimension':expected_dimension,
                          'completed_frame':len(record['frame_coordinates']),
                          'cpu_seconds':time.process_time()-cpu}),flush=True)
    complete=len(record['blocks'])==len(grouped)
    if complete:
        assert len(record['frame_coordinates'])==record['expected_flavour_singlet_dimension']
    record['status']='complete_exact_flavour_frame' if complete else 'partial_frame_development'
    record['code_sha256']={name:sha256((HERE/name).read_bytes()).hexdigest()
                           for name in ('invariant_frame.py','ordered_basis.py')}
    save()
    return record


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power',type=int,default=10)
    parser.add_argument('--scalar-grade',type=int,default=4)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--maximum-blocks',type=int)
    args=parser.parse_args()
    run(args.power,args.scalar_grade,args.out,args.maximum_blocks)
