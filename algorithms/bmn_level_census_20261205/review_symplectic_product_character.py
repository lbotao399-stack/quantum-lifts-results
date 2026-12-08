"""Verify every product relation on all six diagonal entries and every recorded rank minor."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
import json
from math import gcd
from pathlib import Path

from flint import nmod_mat

from compressed_images import setup
from product_quotient import recipes_at


@lru_cache(maxsize=32768)
def exterior_sign(left,right):
    if left & right:
        return 0
    exchanges = sum((right & ((1 << i)-1)).bit_count() for i in range(9) if left & (1 << i))
    return -1 if exchanges % 2 else 1


def multiply(left,right):
    result = {}
    for x,a in left.items():
        for y,b in right.items():
            sign = exterior_sign(x & 511,y & 511)
            if sign:
                # Every even exponent is at most the total flavour degree fifteen.
                result[x+y] = result.get(x+y,0) + sign*a*b
    return {k:v for k,v in result.items() if v}


def diagonal_factors(family):
    @lru_cache(None)
    def trace(letters):
        value = Counter()
        for colour in range(3):
            for diagonal_sign in (1,-1):
                coefficient, word = 1, 0
                for letter in letters:
                    if letter in (3,4,5):
                        bit = 1 << (3*(letter-3)+colour)
                        coefficient *= exterior_sign(word & 511,bit)
                        word |= bit
                    else:
                        species = (0,1,2,6).index(letter)
                        word += 1 << (9+4*(3*species+colour))
                    coefficient *= diagonal_sign
                value[word] += coefficient
        return {k:v for k,v in value.items() if v}

    factors = []
    for g in family:
        value = Counter()
        for (paths,traces),c in g["expr"].items():
            if paths or len(traces) != 1:
                raise ValueError("Expected a single closed trace generator")
            for w,v in trace(traces[0]).items():
                value[w] += c*v
        factors.append({w:v for w,v in value.items() if v})
    return factors


def orbit_count(rows, weight, spin):
    orbits = set()
    for w in {w for row in rows for w in row}:
        colours = []
        charge = [0,0,0]
        twice_spin = 0
        for i in range(3):
            even = tuple((w >> (9+4*(3*j+i))) & 15 for j in range(4))
            odd = tuple((w >> (3*j+i)) & 1 for j in range(3))
            if (sum(even)+sum(odd)) % 2:
                raise ArithmeticError("A symplectic Cartan monomial changes sign under a colour reflection")
            for j in range(3):
                charge[j] += even[j]+even[3]+sum(odd)-odd[j]
            twice_spin += 2*even[3]+sum(odd)
            colours.append((*odd,*even))
        if tuple(charge)!=weight or twice_spin!=spin:
            raise ArithmeticError("The full diagonal monomial lies outside the input charge")
        orbits.add(tuple(sorted(colours)))
    return len(orbits)


def verify_row_span(rows, chosen):
    # The order of the pivot coordinates is obtained from this independent expansion.
    counts = Counter(w for row in rows for w in row)
    where = {w:i for i,w in enumerate(sorted(counts,key=lambda w:(counts[w],-w)))}
    pivots = {}
    selected = set(chosen)
    for i in [*chosen,*(j for j in range(len(rows)) if j not in selected)]:
        row = {where[w]:v for w,v in rows[i].items()}
        while row:
            k = min(row)
            if k not in pivots:
                if i not in selected:
                    raise ArithmeticError("A product is outside the claimed rational row span")
                pivots[k] = row
                break
            basis = pivots[k]
            common = gcd(basis[k],row[k])
            left, right = basis[k]//common, row[k]//common
            for j in row:
                row[j] *= left
            for j,b in basis.items():
                row[j] = row.get(j,0)-right*b
                if not row[j]:
                    del row[j]
            divisor = gcd(*row.values())
            if divisor>1:
                for j in row:
                    row[j] //= divisor
        else:
            if i in selected:
                raise ArithmeticError("A designated basis row is dependent")
    return len(counts)


@lru_cache(maxsize=131072)
def ordered_diagonal(word):
    colours = []
    for i in range(3):
        odd = tuple((word >> (3*j+i)) & 1 for j in range(3))
        even = tuple((word >> (9+4*(3*j+i))) & 15 for j in range(4))
        if (sum(odd)+sum(even)) % 2:
            raise ArithmeticError("A nonzero product coefficient violates colour reflection")
        colours.append((*odd,*even))
    return colours[0]>=colours[1]>=colours[2]


def review_block(block, spin):
    weight = tuple(block["weight"])
    if len(weight)!=3 or tuple(sorted(weight,reverse=True))!=weight or min(weight)<0 or sum(weight)!=15:
        raise ValueError("Expected a dominant level-30 flavour weight")
    family, recipes = recipes_at("Sp3",weight,spin)
    factors = diagonal_factors(family)
    if len(recipes) != block["recipes"] or block["spin"] != spin:
        raise ValueError("The charge or number of proper products differs")

    @lru_cache(maxsize=256)
    def expand(recipe):
        if not recipe:
            return {0:1}
        return multiply(expand(recipe[:-1]),factors[recipe[-1]])

    chosen, columns, rank = block["rows"],block["columns"],block["rank"]
    selected = set(chosen)
    unused = set(range(len(recipes))) - selected
    if (len(chosen) != len(set(chosen)) or len(columns) != len(set(columns))
            or len(chosen) != len(columns) or len(chosen) != rank or any(i<0 or i>=len(recipes) for i in chosen)
            or block["prime"] != 1000003):
        raise ValueError("The recorded ordinary-weight minor has invalid coordinates")
    rows, square = [], {}
    compact = "dependent_rows" in block
    if compact == ("relations" in block):
        raise ValueError("Expected exactly one rational row-span certificate")
    for i,recipe in enumerate(recipes):
        row = expand(tuple(recipe))
        if i in selected:
            square[i] = [row.get(w,0) % 1000003 for w in columns]
        rows.append({w:v for w,v in row.items() if ordered_diagonal(w)} if compact else row)
    expand.cache_clear()
    det = int(nmod_mat([square[i] for i in chosen],1000003).det()) if rank else 1
    square.clear()
    if not det or det != block["determinant"]:
        raise ArithmeticError("The independent signed diagonal minor differs")
    if compact:
        if block["dependent_rows"] != len(unused) or verify_row_span(rows,chosen) != block["orbit_columns"]:
            raise ArithmeticError("The independent rational row reduction differs")
        return weight,rank
    if orbit_count(rows,weight,spin) != block["orbit_columns"]:
        raise ArithmeticError("The signed-permutation orbit count differs")
    for lead,relation in block["relations"]:
        coefficients = dict(relation)
        if (len(coefficients) != len(relation) or lead not in unused or coefficients.get(lead,0)<=0
                or not set(coefficients) <= set(chosen)|{lead} or gcd(*coefficients.values())!=1):
            raise ValueError("The integral relations lack independent leading coefficients")
        residue = {}
        for i,c in coefficients.items():
            if not isinstance(c,int) or not c:
                raise ValueError("The relation coefficients must be nonzero integers")
            for w,v in rows[i].items():
                residue[w] = residue.get(w,0)+c*v
        if any(residue.values()):
            raise ArithmeticError("A relation fails on a full integer polynomial coefficient")
        unused.remove(lead)
    if unused:
        raise ArithmeticError("The minor and integral null vectors do not exhaust the source")
    return weight, rank


def review(record):
    spin = record["spin"]
    if (record["group"], record["level"]) != ("Sp3",30) or spin not in (3,5):
        raise ValueError("Expected the registered symplectic product sector")
    rows = [review_block(b,spin) for b in record["blocks"]]
    ordinary = {v:n for w,n in rows for v in permutations(w)}
    if len(rows)!=27 or len(dict(rows))!=27 or len(ordinary)!=136 or any(min(w)<0 or sum(w)!=15 for w in ordinary):
        raise ValueError("The ordinary weight inventory is incomplete")
    rho = (2,1,0)
    highest = {}
    for w,n in rows:
        value = 0
        for order in permutations(range(3)):
            sign = (-1)**sum(i>j for i,j in combinations(order,2))
            other = tuple(w[i]+rho[i]-rho[order[i]] for i in range(3))
            value += sign*ordinary.get(other,0)
        if value < 0:
            raise ArithmeticError("Negative Weyl character coefficient")
        highest[w] = value
    if ([[list(w),n] for w,n in highest.items()] != record["highest"]
            or sum(ordinary.values()) != record["dimension"]):
        raise ArithmeticError("The independently assembled image character differs")
    return dict(spin=spin,dimension=sum(ordinary.values()),weights=len(ordinary),
                recipes=sum(b["recipes"] for b in record["blocks"]),
                dependent_rows=sum(b["recipes"]-b["rank"] for b in record["blocks"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("certificate",type=Path)
    args = parser.parse_args()
    setup(args.repository.resolve())
    print(json.dumps(review(json.loads(args.certificate.read_bytes()))))
