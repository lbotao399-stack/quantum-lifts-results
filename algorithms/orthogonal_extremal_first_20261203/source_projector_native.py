"""Generate scalar marker singlets from native charges by exact raising kernels.

No determinant coefficient table is an input.  The scalar monomials and both
simple flavour-raising equations are constructed.  Splitting by auxiliary
column weight is an exact direct sum, used only to keep the matrices small.
The diagonal coefficient is one in the repository's existing determinant
differential convention; no physical trace or supercharge is rescaled.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
from types import SimpleNamespace
from types import MethodType
import argparse
import json
import time


def compositions(total, length):
    if length == 1:
        yield (total,)
    else:
        for n in range(total + 1):
            for tail in compositions(total - n, length - 1):
                yield (n,) + tail


def generate(target, page, colours):
    """The first path stratum in increasing number of contracted colour edges."""
    from flint import fmpq_mat
    started = time.monotonic()
    assert len(target) == 5 and target[0] == target[1]
    assert target[2:] == [0, 0, 0] and page > 0
    ancestor = [target[0]-page, target[1]-page, page, page, page]
    assert min(ancestor) >= 0
    # In the zero-contracted-edge stratum there are only single paths.  Each
    # dotted species has three auxiliary exterior markers; the extremal
    # eligible stratum saturates both sets.  This is checked from the charge.
    assert ancestor[:2] == [3,3]
    pfaffian_degree = sum(ancestor)
    assert pfaffian_degree > colours and pfaffian_degree % 2
    scalar_rows = [list(compositions(n,3)) for n in ancestor[2:]]
    monomials = [sum(rows, ()) for rows in product(*scalar_rows)]
    blocks = defaultdict(list)
    for monomial in monomials:
        blocks[tuple(sum(monomial[j::3]) for j in range(3))].append(monomial)
    records = []
    kernels = []
    total_rank = 0
    for column_weight, basis in sorted(blocks.items()):
        codomain = set()
        images = []
        for monomial in basis:
            image = Counter()
            for lower in (1,2):
                upper = lower-1
                for column in range(3):
                    coefficient = monomial[3*lower+column]
                    if coefficient:
                        raised = list(monomial)
                        raised[3*lower+column] -= 1
                        raised[3*upper+column] += 1
                        image[(lower,tuple(raised))] += coefficient
            images.append(image)
            codomain.update(image)
        codomain = sorted(codomain)
        matrix = fmpq_mat([[image.get(word,0) for image in images] for word in codomain])
        reduced, rank = matrix.rref()
        pivots = [next(j for j in range(reduced.ncols()) if reduced[i,j]) for i in range(rank)]
        total_rank += rank
        local_kernels = []
        for j in range(len(basis)):
            if j in pivots:
                continue
            vector = [Fraction() for _ in basis]
            vector[j] = Fraction(1)
            for i,k in enumerate(pivots):
                vector[k] = -Fraction(str(reduced[i,j]))
            assert matrix * fmpq_mat([[str(c)] for c in vector]) == fmpq_mat(len(codomain),1)
            polynomial = {word: c for word,c in zip(basis,vector) if c}
            local_kernels.append([[list(word),str(c)] for word,c in polynomial.items()])
            kernels.append(polynomial)
        records.append({'auxiliary_column_weight': column_weight,
                        'domain_monomials': basis, 'codomain_labels': codomain,
                        'raising_matrix': [[str(matrix[i,j]) for j in range(matrix.ncols())]
                                           for i in range(matrix.nrows())],
                        'rank': rank, 'kernel': local_kernels})
    projectors = []
    diagonal = tuple(ancestor[2+i] if i==j else 0 for i in range(3) for j in range(3))
    for polynomial in kernels:
        scale = polynomial.get(diagonal)
        if not scale:
            raise RuntimeError('A generated invariant lies outside the existing diagonal determinant convention.')
        polynomial = {word:c/scale for word,c in polynomial.items()}
        assert all(c.denominator == 1 for c in polynomial.values())
        weights = []
        for word,c in sorted(polynomial.items()):
            code = sum(n << (3*i) for i,n in enumerate(word))
            differential = c
            for n in word:
                differential *= factorial(n)
            weights.append([code,str(differential)])
        projectors.append({'polynomial': [[list(word),str(c)] for word,c in sorted(polynomial.items())],
                           'differential_weights': weights})
    return {'target_charges': target, 'requested_page': page, 'colours': colours,
            'ancestor_charges': ancestor, 'first_stratum_contracted_edges': 0,
            'source_single_markers': [list(range(n)) for n in ancestor[:2]],
            'pfaffian_degree': pfaffian_degree,
            'scalar_marker_monomials': len(monomials), 'flavour_raising_rank': total_rank,
            'generated_singlet_dimension': len(kernels), 'projectors': projectors,
            'raising_blocks': records, 'wall_seconds': time.monotonic()-started,
            'scope': 'Complete scalar-flavour singlets in the first all-single-path Pfaffian stratum; later path strata are searched only if no requested certificate is found.',
            'normalization': 'Existing diagonal determinant coefficient one; original defining trace and native supercharge.'}


def projector_from_record(record, index=0):
    weights = {int(code):Fraction(c) for code,c in record['projectors'][index]['differential_weights']}
    divisors = set()
    for exponent,_ in record['projectors'][index]['polynomial']:
        for lower in product(*(range(n+1) for n in exponent)):
            divisors.add(sum(n << (3*i) for i,n in enumerate(lower)))
    return SimpleNamespace(weights=weights, divisors=divisors)


def ordered_source(record, index=0):
    """The all-single-path Pfaffian coefficient oracle with bounded caches.

    For each traceless auxiliary matrix M, J M^T J^{-1}=-M.  Reversing an
    auxiliary trace therefore gives (-1)^length times precisely the Koszul
    sign of the odd markers.  This is also the native orthogonal trace
    reversal sign.  Graded cyclicity handles rotations.  Consequently every
    canonically oriented member of the orbit has the SAME full marker
    polynomial, before scalar projection.  One orientation times the orbit
    size is the complete trace-log coefficient, with its original 1/(2L).
    """
    from orthogonal_glueball_first_pair import PfaffianCoefficient, PHI, GHOSTS
    projector = projector_from_record(record, index)
    source = PfaffianCoefficient(0, 0)
    source.weights, source.divisors = projector.weights, projector.divisors
    source.pf_degree = record['pfaffian_degree']
    source.aux_trace = lru_cache(1024)(MethodType(PfaffianCoefficient.aux_trace.__wrapped__, source))
    source.traces_product = lru_cache(1024)(MethodType(PfaffianCoefficient.traces_product.__wrapped__, source))
    source.coefficient = lru_cache(20000)(MethodType(PfaffianCoefficient.coefficient.__wrapped__, source))

    @lru_cache(2048)
    def trace(word):
        encoded = tuple((PHI+GHOSTS).index(letter) for letter in word)
        orbit = {v[i:]+v[:i] for v in (word,word[::-1]) for i in range(len(word))}
        factor = Fraction(len(orbit)*(-1)**(len(word)+1), 2*len(word))
        return {(mask,degree,0): factor*c for (mask,degree),c in source.aux_trace(encoded).items() if c}

    source.trace = trace
    return source


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target', default='[6,6,0,0,0]')
    parser.add_argument('--page', type=int, default=3)
    parser.add_argument('--colours', type=int, default=11)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = generate(json.loads(args.target), args.page, args.colours)
    args.out.write_text(json.dumps(result, indent=2)+'\n')
    print({k:result[k] for k in ('scalar_marker_monomials','flavour_raising_rank','generated_singlet_dimension','pfaffian_degree','wall_seconds')})
