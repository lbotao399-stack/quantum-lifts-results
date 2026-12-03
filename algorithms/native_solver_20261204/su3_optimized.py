"""Exact SU(3) kernels; optimizations change arithmetic, never native spaces.

All denominators, dimensions, bases and pivots are constructed during a run.
Integer CSR products have a proved worst-case bound before using int64.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import ceil, gcd, lcm, isqrt
from pathlib import Path
import json
import pickle
import sys
import time

import numpy as np
from scipy.sparse import csr_matrix
from flint import fmpq_mat, nmod_mat

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / 'su3_generator_20261124'
sys.path.insert(0, str(ORIGINAL))
import trace_algebra as algebra
import characters
import finite_frame as frame
import maps


def log(**value):
    print(json.dumps(value), flush=True)


def enable_caches():
    fw = algebra.fw
    for name, limit in [('word_parity', 100000), ('canon_word', 100000), ('Q_multi', 30000)]:
        function = getattr(fw, name)
        if not hasattr(function, 'cache_info'):
            setattr(fw, name, lru_cache(maxsize=limit)(function))


def check_letter_nilpotence(letters):
    """Check Q0^2 before trace identities in the full free associative algebra.

    The square of an odd derivation is an even derivation.  Consequently its
    vanishing on every generating letter proves its vanishing on every word,
    multitrace and linear combination, with no cochain direction omitted.
    """
    from fortuity.full.letters import Q_letter, is_ferm
    expanded = set(letters)
    for letter in tuple(expanded):
        for _, left, right in Q_letter(letter):
            expanded.update((left, right))
    for letter in expanded:
        result = Counter()
        for coefficient, left, right in Q_letter(letter):
            for value, a, b in Q_letter(left):
                result[a, b, right] += coefficient * value
            for value, a, b in Q_letter(right):
                result[left, a, b] += coefficient * value * (-1 if is_ferm(left) else 1)
        assert not {word: value for word, value in result.items() if value}
    return dict(generating_letters=len(expanded), free_associative_residuals=0,
                universal_extension='The square of the native odd derivation is an even derivation.')


def prepare(length, output):
    enable_caches()
    started = time.monotonic()
    rows = algebra.highest_weights(length, progress=lambda v: log(**v))
    expected = characters.singlets(length, length)['dotted_singlets']
    assert len(rows) == expected
    letters = {letter for row in rows for word in row for trace in word for letter in trace}
    nilpotence = check_letter_nilpotence(letters)
    # The declared complete complex has only the two maps 6->7 and 7->8.
    images = list(map(algebra.differential, rows)) if length < 8 else []
    plan = dict(length=length, parity=-1, weight=[3, 0, 0, 4, 4],
                sources=rows, images=images, universal_nilpotence=nilpotence)
    Path(output).write_bytes(pickle.dumps(plan, protocol=5))
    log(stage='complete_native_basis', length=length, dimension=len(rows),
        source_terms=sum(map(len, rows)), image_terms=sum(map(len, images)),
        seconds=time.monotonic()-started)


def block_dimensions(length, size=3):
    answer = Counter()
    for plus, minus, sign in [(4, 4, 1), (5, 3, -1)]:
        for content in algebra.contents(length, plus, minus):
            counts = Counter(content)
            bosons = tuple(sorted((n for letter, n in counts.items() if not algebra.is_ferm(letter)), reverse=True))
            fermions = tuple(sorted((n for letter, n in counts.items() if algebra.is_ferm(letter)), reverse=True))
            key = tuple(sorted(Counter((len(theta), a+b) for a, b, theta in content).items()))
            answer[key] += sign * characters.odd_dimension(bosons, fermions, size)
    assert all(n >= 0 for n in answer.values())
    assert sum(answer.values()) == characters.singlets(length, size)['dotted_singlets']
    return answer


def finite_frames(plan, work):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    assert not any(work.iterdir())
    lib = frame.library(work.parent/'integer_frame.so')
    groups = defaultdict(list)
    for index, row in enumerate(plan['sources']):
        groups[algebra.skeleton(row)].append(index)
    expected = block_dimensions(plan['length'])
    receipt = []
    for index, (key, indices) in enumerate(sorted(groups.items())):
        started = time.monotonic()
        rows = [plan['sources'][j] for j in indices]
        degree = plan['length']-3
        # Character dimensions are computed from the complete tensor character,
        # independently of trace evaluation and elimination.
        points = ceil((expected[key]+10)/(degree+1))
        seed = 240511+997*plan['length']+17191*index
        alphabet = sorted({letter for row in rows for word in row for trace in word for letter in trace})
        attempts = []
        while True:
            values, bounds = frame.evaluate(rows, degree, points, seed, lib, alphabet)
            columns = frame.pivots(nmod_mat(values.tolist(), frame.PRIME))
            basis_rows = frame.pivots(nmod_mat(values[:, columns].T.tolist(), frame.PRIME))
            assert len(columns) == len(basis_rows) <= expected[key]
            attempts.append(dict(points=points,seed=seed,rank=len(columns),required=expected[key]))
            if len(columns) == expected[key]: break
            log(stage='expanded_rank_deficient_frame',length=plan['length'],block=index,**attempts[-1])
            points = max(points+8,ceil(points*3/2))
            seed += 1000003
        minor = values[np.ix_(basis_rows, columns)]
        determinant = int(nmod_mat(minor.tolist(), frame.PRIME).det())
        assert determinant
        coordinate = fmpq_mat(minor.T.tolist()).solve(fmpq_mat(values[:, columns].T.tolist())).transpose()
        assert coordinate*fmpq_mat(minor.tolist()) == fmpq_mat(values[:, columns].tolist())
        block = dict(skeleton=key, indices=indices, alphabet=alphabet, points=points,
                     seed=seed, degree=degree, columns=columns, basis_rows=basis_rows,
                     determinant_mod_prime=determinant, prime=frame.PRIME,
                     bounds=bounds, minor=minor, values=values[:, columns],
                     coordinates=frame.rational_array(coordinate), character_dimension=expected[key],attempts=attempts)
        (work/f'frame_{index:02d}.pkl').write_bytes(pickle.dumps(block, protocol=5))
        receipt.append((len(rows), len(basis_rows)))
        log(stage='complete_finite_frame', length=plan['length'], block=index,
            formal=len(rows), native=len(basis_rows), points=points,
            seconds=time.monotonic()-started)
    assert all(expected[key] == 0 for key in set(expected)-set(groups))
    summary = dict(length=plan['length'], formal=sum(a for a,b in receipt),
                   finite=sum(b for a,b in receipt), relations=sum(a-b for a,b in receipt), blocks=receipt)
    (work/'receipt.json').write_text(json.dumps(summary, indent=2)+'\n')
    return summary


def integral_rows(rows):
    denominator = lcm(*(value.denominator if hasattr(value, 'denominator') else 1
                        for row in rows for value in row.values()))
    return [{key: int(value*denominator) for key, value in row.items() if value} for row in rows], denominator


def integer_combine(recipe, rows):
    result = Counter()
    for index, coefficient in recipe.items():
        for word, value in rows[index].items():
            result[word] += coefficient*value
    return {word: value for word, value in result.items() if value}


def exact_combine(recipe, rows):
    integral, denominator = integral_rows([recipe])
    if all(isinstance(v, int) for r in rows for v in r.values()):
        return {key: Fraction(value, denominator) for key,value in integer_combine(integral[0], rows).items()}
    return maps.sparse_combine(recipe, rows)


def stable_map(source, target):
    basis = [{word: int(value) for word,value in row.items()
              if word <= algebra.conjugate_word(word)[1]} for row in target['sources']]
    leading = {max(row): i for i, row in enumerate(basis)}
    assert len(leading) == len(basis)
    denominator = lcm(*(abs(row[max(row)]) for row in basis))
    answer = []
    inputs, input_denominator = integral_rows(source['images'])
    for original in inputs:
        remaining = {word: value*denominator for word,value in original.items()
                     if word <= algebra.conjugate_word(word)[1]}
        coordinates = {}
        while remaining:
            word = max(remaining)
            index = leading[word]
            coefficient, remainder = divmod(remaining[word], basis[index][word])
            if remainder:
                # Correct for arbitrary triangular bases; no denominator is
                # guessed from archived maps.  This branch is an exact fallback.
                return maps.stable_map(source, target)
            coordinates[index] = coefficient
            for key,value in basis[index].items():
                changed = remaining.get(key,0)-coefficient*value
                if changed: remaining[key] = changed
                else: remaining.pop(key,None)
        assert integer_combine(coordinates, target['sources']) == {
            word:int(value*denominator) for word,value in original.items()}
        answer.append({j:Fraction(value,denominator*input_denominator) for j,value in coordinates.items()})
    return answer


def integer_csr(rows, width):
    values, columns, starts = [], [], [0]
    for row in rows:
        for j,value in row.items():
            if value:
                values.append(int(value)); columns.append(j)
        starts.append(len(values))
    assert max(map(abs,values),default=0) < 2**63
    return csr_matrix((np.asarray(values,np.int64),columns,starts),shape=(len(rows),width))


def safe_product(left, right):
    bound = max((sum(abs(int(v)) for v in left.data[left.indptr[i]:left.indptr[i+1]])
                 for i in range(left.shape[0])), default=0) * max(map(lambda v:abs(int(v)),right.data),default=0)
    assert bound < 2**63, ('int64 product bound failed',bound)
    result = left@right
    result.eliminate_zeros()
    return result, bound


def matrix_rows(matrix, denominator):
    return [{int(j):Fraction(int(c),denominator) for j,c in zip(
        matrix.indices[matrix.indptr[i]:matrix.indptr[i+1]],matrix.data[matrix.indptr[i]:matrix.indptr[i+1]]) if c}
        for i in range(matrix.shape[0])]


def build_maps(work, length):
    work = Path(work)
    source = pickle.loads((work/f'stable{length}.pkl').read_bytes())
    target = pickle.loads((work/f'stable{length+1}.pkl').read_bytes())
    stable = stable_map(source,target)
    source_basis, source_coordinates = maps.finite_coordinates(work/f'frame{length}',len(source['sources']))
    target_basis, target_coordinates = maps.finite_coordinates(work/f'frame{length+1}',len(target['sources']))
    differential, dq = integral_rows(stable)
    target_map, dt = integral_rows(target_coordinates)
    source_map, ds = integral_rows(source_coordinates)
    complete, first_bound = safe_product(integer_csr(differential,len(target_map)),
                                        integer_csr(target_map,len(target_basis)))
    restriction = complete[source_basis]
    reconstructed, second_bound = safe_product(integer_csr(source_map,len(source_basis)),restriction)
    assert max(map(lambda v:abs(int(v)),complete.data),default=0)*ds < 2**63
    difference = complete*ds-reconstructed
    difference.eliminate_zeros()
    assert difference.nnz == 0
    finite = matrix_rows(restriction,dq*dt)
    result = dict(length=length,stable=stable,finite=finite,source_basis=source_basis,target_basis=target_basis,
                  complete_relation_verification=dict(rows=len(stable),zero_residual_entries=True,
                      cleared_denominators=[dq,dt,ds],integer_product_bounds=[first_bound,second_bound]))
    (work/f'map{length}.pkl').write_bytes(pickle.dumps(result,protocol=5))
    log(stage='complete_native_maps',length=length,formal=len(stable),native=len(finite),
        stable_nonzero=sum(map(len,stable)),finite_nonzero=sum(map(len,finite)))
    return result


def zero_compositions(rows, following):
    left, dl = integral_rows(rows)
    right, dr = integral_rows(following)
    width = 1+max((j for row in right for j in row),default=-1)
    result,bound = safe_product(integer_csr(left,len(right)),integer_csr(right,width))
    assert not result.nnz
    return dict(rows=len(rows),columns=width,cleared_denominators=[dl,dr],integer_bound=bound)


def component_rank(rows, prime=frame.PRIME):
    """Nonzero block minors after exact support-graph decomposition.

    No rational upper bound is inferred from a modular zero.  Callers certify
    upper bounds by exact cycle spans and complete native dimensions.
    """
    parent = list(range(len(rows)))
    owner = {}
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i,row in enumerate(rows):
        for j in row:
            if j in owner: parent[root(i)] = root(owner[j])
            else: owner[j] = i
    groups = defaultdict(list)
    for i,row in enumerate(rows):
        if row: groups[root(i)].append(i)
    parts = []
    for indices in groups.values():
        columns = sorted({j for i in indices for j in rows[i]})
        ids = {j:k for k,j in enumerate(columns)}
        matrix = nmod_mat(len(indices),len(columns),prime)
        for local,i in enumerate(indices):
            for j,c in rows[i].items():
                c = Fraction(c)
                matrix[local,ids[j]] = c.numerator*pow(c.denominator,-1,prime)%prime
        chosen_rows = frame.pivots(matrix.transpose())
        chosen_columns = frame.pivots(matrix)
        assert len(chosen_rows) == len(chosen_columns)
        minor = nmod_mat([[matrix[i,j] for j in chosen_columns] for i in chosen_rows],prime)
        determinant = int(minor.det())
        assert determinant
        parts.append(dict(rows=[indices[i] for i in chosen_rows],columns=[columns[j] for j in chosen_columns],
                          determinant=determinant,source_rows=indices,source_columns=columns))
    return dict(prime=prime,rank=sum(len(p['rows']) for p in parts),components=parts,
                proof='Disjoint complete support components; every listed minor is nonzero.')


def reconstruct_rational(value,modulus):
    value=int(value)%modulus
    if not value:return Fraction(0)
    bound=isqrt(modulus//2)
    r0,r1,t0,t1=modulus,value,0,1
    while abs(r1)>bound:
        quotient=r0//r1
        r0,r1,t0,t1=r1,r0-quotient*r1,t1,t0-quotient*t1
    if not t1 or abs(t1)>bound or gcd(r1,t1)!=1:
        raise ValueError('rational reconstruction not yet unique')
    result=Fraction(r1,t1)
    if gcd(result.denominator,modulus)!=1 or result.numerator*pow(result.denominator,-1,modulus)%modulus!=value:
        raise ValueError('reconstruction congruence failed')
    return result


def rational_rank_relations(rows,width):
    """Characteristic-zero rank upper certificate, reconstructed then VERIFIED.

    Reconstruction is a proposal only.  Every final relation is multiplied
    against the entire rational matrix using exact bounded integer arithmetic.
    Distinct free columns certify independence of all relations over Q.
    """
    from extract import modular
    from flint import fmpz
    prime=frame.PRIME;modulus=1;accumulated=None;failures=[];primes=[]
    selected=None;free=None
    while True:
        # extract.modular fixes its old prime; use an explicit matrix here.
        matrix=nmod_mat(width,len(rows),prime)
        for i,row in enumerate(rows):
            for j,value in row.items():
                value=Fraction(value)
                matrix[j,i]=value.numerator*pow(value.denominator,-1,prime)%prime
        reduced,rank=matrix.rref()
        pivots=[];column=0
        for i in range(rank):
            while not reduced[i,column]:column+=1
            pivots.append(column);column+=1
        if selected is None:
            selected=pivots;free=[j for j in range(len(rows)) if j not in selected]
        assert selected==pivots
        residues=np.asarray([[-int(reduced[i,j])%prime for i in range(rank)] for j in free],dtype=np.int64)
        if accumulated is None:
            accumulated=residues.astype(object);modulus=prime
        else:
            accumulated=accumulated+modulus*((residues-accumulated%prime)*pow(modulus%prime,-1,prime)%prime)
            modulus*=prime
        primes.append(prime)
        try:
            lookup={int(value):reconstruct_rational(int(value),modulus) for value in np.unique(accumulated)}
            relations=[]
            for j,residue in zip(free,accumulated):
                recipe={j:Fraction(1)}
                recipe.update({selected[i]:lookup[int(value)] for i,value in enumerate(residue) if value})
                relations.append(recipe)
            check=zero_compositions(relations,rows)
            return dict(rank=rank,free_rows=free,selected_rows=selected,relations=relations,
                        primes=primes,failed_reconstructions=failures,exact_full_matrix_check=check)
        except (ValueError,AssertionError) as error:
            failures.append(dict(modulus=str(modulus),failure=str(error)))
        prime+=2
        while not fmpz(prime).is_prime():prime+=2
