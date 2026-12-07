"""Certify a complete charge sector by evaluating its products and translations on traceless diagonal fields."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path
import random
from zipfile import ZipFile

from flint import fmpz_mat, nmod_mat
from low_levels import derivative, native
from schur_characters import branching
from weight_columns import classes, name

PRIME = 1000003


@lru_cache(maxsize=32768)
def odd_prefix(mask):
    if not mask:
        return 0
    first = mask & -mask
    return (first-1) ^ odd_prefix(mask-first)


def multiply(left, right):
    result = defaultdict(int)
    for (a, i), x in left.items():
        prefix = odd_prefix(i)
        for (b, j), y in right.items():
            if not i & j:
                sign = -1 if (prefix & j).bit_count() % 2 else 1
                result[a+b,i|j] += sign*x*y
    return {k:c for k,c in result.items() if c}


class Diagonal:
    def __init__(self, n, charge):
        from fortuity.full.letters import is_ferm
        self.fields = {}
        self.n = n
        self.width = (sum(charge)+1).bit_length()
        theta = [i for i,k in enumerate(charge[2:]) if k]
        letters = [(a,b,s) for a in range(charge[0]+1) for b in range(charge[1]+1)
                   for k in range(len(theta)+1) for s in combinations(theta,k) if a or b or s]
        self.basis = letters
        for number, letter in enumerate(letters):
            diagonal = []
            for colour in range(n-1):
                index = number*(n-1)+colour
                key = (0,1<<index) if is_ferm(letter) else (1<<(self.width*index),0)
                diagonal.append({key:1})
            diagonal.append({k:-1 for point in diagonal for k in point})
            self.fields[letter] = diagonal

    @lru_cache(maxsize=8192)
    def trace(self, trace):
        answer = Counter()
        for colour in range(self.n):
            value = {(0,0):1}
            for letter in trace:
                value = multiply(value,self.fields[letter][colour])
            answer.update(value)
        return {k:c for k,c in answer.items() if c}

    @lru_cache(maxsize=512)
    def word(self, word):
        if len(word)==1:
            return self.trace(word[0])
        value = {(0,0):1}
        for tr in word:
            value = multiply(value,self.trace(tr))
        return value

    def expression(self, terms):
        result = defaultdict(int)
        for word, factor in terms.items():
            for k,v in self.word(word).items():
                result[k] += factor*v
        return {k:v for k,v in result.items() if v}


def integral_classes(record):
    result = classes(record)
    for vectors in result.values():
        for vector in vectors:
            denominator = lcm(*(int(c.q) for c in vector.values()))
            for word in vector:
                vector[word] = int(vector[word]*denominator)
    return result


def native_parents(base,n,w,counts_only=False, *, products_only=False):
    result = {}
    missing = []
    with ZipFile(base) as z:
        available = set(z.namelist())
        for lower in product(*(range(x+1) for x in w)):
            if any(lower) and lower!=w:
                if name(n,lower) not in available:
                    missing.append(lower)
                    continue
                record = json.loads(z.read(name(n,lower)))
                if tuple(record['weight']) != lower or any(s['fortuitous_quotient'] for row in record['rows'] for s in row['sectors']):
                    raise ValueError('A lower charge is inconsistent or lacks a stable lift')
                if counts_only:
                    result[lower] = {(row["length"], s["parity"]): range(s["cohomology"])
                                     for row in record["rows"] for s in row["sectors"] if s["cohomology"]}
                else:
                    result[lower] = integral_classes(record)
    for lower in missing:
        other = tuple(i-j for i,j in zip(w,lower,strict=True))
        if ((not products_only and other in ((1,0,0,0,0),(0,1,0,0,0)))
                or other not in result or result[other]):
            raise ValueError(('Missing a translation source or a possible nonzero proper factor',lower))
        # This absent factor is used only in products with a certified zero space.
        result[lower] = {}
    return result


def weight_dims(source,n,w):
    table = json.loads(source.read_bytes())
    if table['colours'] != n or sum(w) > table['maximum']:
        raise ValueError('The Taylor multiplicities do not cover the requested charge')
    certificate = table['degrees'][sum(w)]
    coefficients = branching(w)
    weights = [coefficients.get(tuple(shape),0) for shape in certificate['diagrams']]
    return {(y,p):tuple(sum(c*m[i*5+j] for c,m in zip(weights,certificate['multiplicities'],strict=True))
                        for j in (2,4)) for i,(y,p) in enumerate(certificate['coordinates'])}


def iter_dressings(su, cartan, parents, w, y, p, read_sector=None, *, products_only=False):
    archived = read_sector is not None
    if read_sector is None:
        def read_sector(charge, length, parity):
            return parents[charge][length, parity]
    def evaluate(vector):
        value = cartan.expression(vector)
        if products_only:
            # A selected product minor needs the resulting polynomial only.
            cartan.word.cache_clear()
            cartan.trace.cache_clear()
        return value

    @lru_cache(maxsize=8 if products_only else None)
    def parent_diagonal(charge, length, parity, index):
        return evaluate(read_sector(charge, length, parity)[index])
    for lower,left in parents.items():
        upper = tuple(a-b for a,b in zip(w,lower,strict=True))
        if lower>upper:
            continue
        for (length,parity), reps in left.items():
            other = y-length, p*parity
            count = len(parents[upper].get(other,()))
            if not count:
                continue
            for i in range(len(reps)):
                value_left = evaluate(read_sector(lower, length, parity)[i])
                for j in range(count):
                    if lower==upper and (length,parity,i)>(*other,j):
                        continue
                    value = multiply(value_left, parent_diagonal(upper,*other,j))
                    if value:
                        yield [lower,length,parity,i,upper,*other,j], value
            # A charge, length and parity have only one complementary sector.
            parent_diagonal.cache_clear()
        if archived:
            cartan.word.cache_clear()
            cartan.trace.cache_clear()
    if products_only:
        return
    for direction in (0,1):
        if w[direction]:
            parent = list(w)
            parent[direction] -= 1
            if (y,p) not in parents[tuple(parent)]:
                continue
            for i, vector in enumerate(read_sector(tuple(parent), y, p)):
                value = cartan.expression(derivative(su,vector,direction))
                if value:
                    yield [direction,i], value


def archived_dressings(su, cartan, base, n, counts, w, y, p, *, products_only=False):
    with ZipFile(base) as archive:
        @lru_cache(maxsize=2)
        def vectors(charge, length, parity):
            record = json.loads(archive.read(name(n, charge)))
            row, = (row for row in record["rows"] if row["length"] == length)
            sector, = (s for s in row["sectors"] if s["parity"] == parity)
            selected = dict(length=length, words=row["words"], sectors=[sector])
            return integral_classes(dict(rows=[selected]))[length, parity]
        try:
            yield from iter_dressings(su, cartan, counts, w, y, p, vectors, products_only=products_only)
        finally:
            vectors.cache_clear()
            cartan.word.cache_clear()
            cartan.trace.cache_clear()


def translation_upper(base, n, w, y, p, parents, diagonal):
    """Count translation columns and subtract independent commuting-derivative relations."""
    sizes = []
    for direction in (0, 1):
        if w[direction]:
            pred = list(w)
            pred[direction] -= 1
            sizes.append(len(parents[tuple(pred)].get((y,p), ())))
    if len(sizes) != 2 or not min(sizes) or y == 0:
        return sum(sizes)
    common = (w[0]-1, w[1]-1, *w[2:])
    count = len(parents.get(common, {}).get((y,p), ()))
    if not count:
        return sum(sizes)

    from sparse_minor import minor
    with ZipFile(base) as archive:
        record = json.loads(archive.read(name(n, common)))
    row, = (row for row in record["rows"] if row["length"] == y)
    sector, = (s for s in row["sectors"] if s["parity"] == p)
    vectors = integral_classes(dict(rows=[dict(length=y, words=row["words"], sectors=[sector])]))[y,p]
    if len(vectors) != count:
        raise ValueError("The common translation parent has a different basis")
    positions, columns = {}, []
    for vector in vectors:
        poly = diagonal.expression(vector)
        columns.append({positions.setdefault(key, len(positions)): value % PRIME
                        for key, value in poly.items() if value % PRIME})
    independent = len(minor(len(positions), columns)["columns"])
    diagonal.word.cache_clear()
    diagonal.trace.cache_clear()
    return sum(sizes) - independent


def dressing_columns(su, cartan, parents, w, y, p):
    columns, labels = [], []
    for label, value in iter_dressings(su, cartan, parents, w, y, p):
        labels.append(label)
        columns.append(value)
    nproducts = sum(len(label) == 8 for label in labels)
    return columns,labels,nproducts


def pivot_indices(matrix):
    reduced, rank = matrix.rref()
    result = []
    start = 0
    for i in range(rank):
        while not reduced[i,start]:
            start += 1
        result.append(start)
        start += 1
    return result


def coefficient_rows(columns,dimension):
    sparse = defaultdict(list)
    for j, poly in enumerate(columns):
        for k,v in poly.items():
            sparse[k].append((j,v))
    keys = sorted(sparse)
    random.Random(1795).shuffle(keys)
    selected=[]
    for start in range(0,len(keys),512):
        batch = selected+keys[start:start+512]
        matrix = nmod_mat(len(columns),len(batch),PRIME)
        for i,key in enumerate(batch):
            for j,v in sparse[key]:
                matrix[j,i] = v % PRIME
        selected = [batch[i] for i in pivot_indices(matrix)]
        if len(selected)>=dimension:
            break
    return selected


def certificate(columns,labels,nproducts,h,pcount):
    selected = coefficient_rows(columns,h)
    observed = len(selected)
    if observed!=h:
        raise ArithmeticError(('The diagonal image does not attain the known cohomology dimension',observed,h))
    tests = [[poly.get(key,0) for poly in columns] for key in selected]
    mod = nmod_mat([[v%PRIME for v in row] for row in tests],PRIME)
    cols = pivot_indices(mod)
    independent_products = [j for j in cols if j<nproducts]
    if len(independent_products)!=pcount:
        raise ArithmeticError(('The displayed proper-product rank differs',len(independent_products),pcount))
    det = int(nmod_mat([[row[j]%PRIME for j in cols] for row in tests],PRIME).det())
    translations = [row[nproducts:] for row in tests]
    trank = int(fmpz_mat(translations).rank()) if translations[0] else 0
    return dict(cohomology=h,cartan_lower=h,products=pcount,translations=trank,intersection=pcount+trank-h,
                coordinate_monomials=selected,basis=[labels[j] for j in cols],determinant=det)


def run(repository,base,schur,n,w):
    su = native(repository)
    cartan = Diagonal(n,w)
    parents = native_parents(base,n,w)
    rows = []
    for (y,p),(h,pcount) in weight_dims(schur,n,w).items():
        if h:
            columns,labels,nproducts = dressing_columns(su,cartan,parents,w,y,p)
            result = certificate(columns,labels,nproducts,h,pcount)
            rows.append(dict(length=y,parity=p,**result))
    return dict(colours=n,weight=w,prime=PRIME,base_sha256=sha256(base.read_bytes()).hexdigest(),
                schur_sha256=sha256(schur.read_bytes()).hexdigest(),letters=cartan.basis,
                exponent_bits=cartan.width,registered_blocks=2*(sum(w)+1),nonzero_sectors=rows)


if __name__ == '__main__':
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument('--repository',type=Path,required=True)
    opt.add_argument('--base',type=Path,required=True)
    opt.add_argument('--schur',type=Path,required=True)
    opt.add_argument('--colours',type=int,choices=(3,4),required=True)
    opt.add_argument('--weight',type=int,nargs=5,required=True)
    mode = opt.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path)
    mode.add_argument('--verify',type=Path)
    args = opt.parse_args()
    result = run(args.repository.resolve(),args.base,args.schur,args.colours,tuple(args.weight))
    encoded = (json.dumps(result,separators=(',',':'))+'\n').encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif encoded != args.verify.read_bytes():
        raise ArithmeticError('The reconstructed diagonal certificate differs')
