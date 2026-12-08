"""Expand skew-matrix traces and Pfaffians and contract each independent colour monomial."""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, gcd
from pathlib import Path
import sys

from flint import fmpz_mat


def product(left, right):
    result = Counter()
    for a,c in left.items():
        for b,d in right.items():
            result[a+b] += c*d
    return {k:c for k,c in result.items() if c}


def traces(variables, largest):
    powers = {k:Counter() for k in range(2,largest+1,2)}
    for start in range(6):
        paths = [Counter() for _ in range(6)]
        paths[start][0] = 1
        for step in range(1,largest+1):
            following = [Counter() for _ in range(6)]
            for i,terms in enumerate(paths):
                for j in range(6):
                    if i==j:
                        continue
                    sign = 1 if i<j else -1
                    var = variables[min(i,j),max(i,j)]
                    for key,c in terms.items():
                        following[j][key+var] += sign*c
            paths = following
            if step in powers:
                powers[step].update(paths[start])
    return {k:{m:c for m,c in v.items() if c} for k,v in powers.items()}


def native_inputs(production):
    folder = Path(__file__).resolve().parents[1]/"discovery_identity_20261205"
    vendor = production/"algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor"
    files = {folder/"pfaffian.py":"2cf90c93c5c73d2bb44755f8077dbb30fcd9086a7d4214e1085d24563ababccb",
             vendor/"fortuity/full/letters.py":"0b3561e55f22d5135f2a04ba2996f1652e92af135556a7388fd423974072c8c5",
             production/"algorithms/perturbative_cartan_targets.md":"b107a66d00c105379771911fab6f8dea82a04398b2898ee5eadecebff4b08ecd"}
    if any(sha256(p.read_bytes()).hexdigest()!=h for p,h in files.items()):
        raise ValueError("The native Pfaffian, superfield or Cartan theorem differs")
    sys.path[:0] = [str(folder), str(vendor)]
    from pfaffian import pfaffian_matchings
    from fortuity.full.letters import letters_up_to, Q_letter
    letters = [v for v in letters_up_to(0,0) if set(v[2]) <= {0}]
    if letters!=[(0,0,(0,))] or Q_letter(letters[0]):
        raise ValueError("The scalar block has a different native classical complex")
    return pfaffian_matchings,{p.name:h for p,h in files.items()}


def integer_kernel(gram):
    kernel, count = fmpz_mat(gram).nullspace()
    basis = []
    for j in range(count):
        row = [int(kernel[i,j]) for i in range(len(gram))]
        divisor = gcd(*row)
        if next(x for x in row if x)<0:
            divisor *= -1
        basis.append([x//divisor for x in row])
    return basis


@cache
def wick_multiplicity(monomial):
    value = 1
    while monomial:
        value *= factorial(monomial & 15)
        monomial >>= 4
    return value


def cartan_test(operators,variables):
    planes = [variables[i,i+1] for i in (0,2,4)]
    mask = sum(15*k for k in planes)
    projected = [{tuple((key//k)&15 for k in planes):c for key,c in v.items() if not key & ~mask}
                 for v in operators]
    points = [(1,2,3),(1,2,4),(1,3,4),(2,3,5),(1,4,6),(2,5,7)]
    scalar, descendant = [], []
    for point in points:
        @cache
        def coefficient(exponents):
            # After setting the first dotted jets to zero, each individual
            # matrix entry supplies a scalar or a mixed jet in any flavour.
            terms = {(0,0,0):1}
            for value, degree in zip(point,exponents,strict=True):
                for _ in range(degree):
                    expanded = Counter()
                    for (f,g,mixed), c in terms.items():
                        for a,b in ((0,0),(1,0),(0,1)):
                            for d in (0,1):
                                key = f+a,g+b,mixed+d
                                if max(key)<=1:
                                    expanded[key] += value*c
                    terms = expanded
            return terms.get((0,0,0),0),terms.get((1,1,1),0)

        scalar.append([sum(c*coefficient(e)[0] for e,c in v.items()) for v in projected])
        descendant.append([sum(c*coefficient(e)[1] for e,c in v.items()) for v in projected])
        coefficient.cache_clear()
    ratios = {divmod(b,a) for r,s in zip(scalar,descendant,strict=True) for a,b in zip(r,s,strict=True) if a}
    if any(b and not a for r,s in zip(scalar,descendant,strict=True) for a,b in zip(r,s,strict=True)) or len(ratios)!=1:
        raise ArithmeticError("The mixed-jet projections differ")
    ratio,remainder = ratios.pop()
    if remainder:
        raise ArithmeticError("Nonintegral descendant coefficient")
    return dict(points=points,scalar_evaluations=scalar,descendant_evaluations=descendant,
                scalar_rank=fmpz_mat(scalar).rank(),descendant_rank=fmpz_mat(descendant).rank(),multiplier=ratio)


def calculate(production):
    matchings,pins = native_inputs(production)
    # Each exponent is at most eleven. Four bits per independent skew entry
    # exactly encode multiplication by ordinary integer addition.
    variables = {pair:1<<(4*i) for i,pair in enumerate(combinations(range(6),2))}
    pfaffian = {sum(variables[pair] for pair in edges):sign for sign,edges in matchings(tuple(range(6)))}
    powers = traces(variables,8)
    words = [(2,2,2,2),(2,2,4),(4,4),(2,6),(8,)]
    operators = []
    for factors in words:
        op = pfaffian
        for k in factors:
            op = product(op,powers[k])
        operators.append(op)
    gram = [[sum(c*second.get(key,0)*wick_multiplicity(key) for key,c in first.items())
             for second in operators] for first in operators]
    relations = integer_kernel(gram)
    monomials = set().union(*(v.keys() for v in operators))
    for coeffs in relations:
        if any(sum(c*v.get(k,0) for c,v in zip(coeffs,operators,strict=True)) for k in monomials):
            raise ArithmeticError("A two-point null vector is nonzero on the full colour space")
    wick_multiplicity.cache_clear()
    return dict(input_sha256=pins,independent_colour_entries=len(variables),pfaffian_monomials=len(pfaffian),
                trace_powers=words,monomials_by_operator=[len(v) for v in operators],
                distinct_monomials=len(monomials),gram=gram,rank=fmpz_mat(gram).rank(),relations=relations,
                cartan=cartan_test(operators,variables))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--production",type=Path,required=True)
    output=parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out",type=Path)
    output.add_argument("--verify",type=Path)
    args=parser.parse_args()
    actual=calculate(args.production.resolve())
    raw=(json.dumps(actual,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ValueError("The native Wick calculation differs")
    print(actual["rank"],actual["relations"],actual["cartan"]["multiplier"])
