"""Check diagonal coefficient determinants using ordinary sorted monomials and commuting translations."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq, fmpq_mat, nmod_mat

from low_levels import native
from cochains import as_word, multiply
from review_schur_census import coefficients


class CoordinateCheck:
    def __init__(self, archive, n, weight, letters):
        from fortuity.full.letters import is_ferm

        self.archive = archive
        self.n = n
        self.weight = weight
        self.odd = set()
        self.values = {}
        self.variables = []
        for letter in letters:
            indices = []
            for colour in range(n-1):
                index = len(self.variables)
                self.variables.append((letter,colour))
                if is_ferm(letter):
                    self.odd.add(index)
                indices.append(index)
            self.values[letter] = [{(i,):1} for i in indices] + [{(i,):-1 for i in indices}]

    @lru_cache(maxsize=4096)
    def trace(self, letters):
        total = Counter()
        for colour in range(self.n):
            term = {():1}
            for letter in letters:
                term = multiply(term,self.values[letter][colour],self.odd)
            total.update(term)
        return {m:c for m,c in total.items() if c}

    @lru_cache(maxsize=512)
    def evaluate(self, word):
        expression = {():1}
        for tr in word:
            expression = multiply(expression,self.trace(tr),self.odd)
        return expression

    @lru_cache(maxsize=None)
    def sector(self, weight, length, parity):
        name = f"su{self.n}/" + "-".join(map(str,weight)) + ".json"
        column = json.loads(self.archive.read(name))
        if tuple(column['weight']) != weight:
            raise ValueError('Incorrect lower charge')
        for row in column['rows']:
            if row['length'] == length:
                sector, = (s for s in row['sectors'] if s['parity']==parity)
                return tuple(map(as_word,row['words'])), sector
        return (), {'cohomology':0, 'translations':[]}

    @lru_cache(maxsize=None)
    def vector(self, weight, length, parity, index):
        words, row = self.sector(weight,length,parity)
        if not (0 <= index < row['cohomology']) or row['fortuitous_quotient']:
            raise ValueError('Invalid lower representative or stable image')
        terms = [(words[i],fmpq(c)) for i,j,c in row['class_representatives']['entries'] if j==index]
        scale = lcm(*(int(c.q) for _,c in terms))
        return [(w,int(c*scale)) for w,c in terms]

    def polynomial(self, terms):
        result = Counter()
        for word,c in terms:
            for monomial,value in self.evaluate(word).items():
                result[monomial] += c*value
        return {k:v for k,v in result.items() if v}

    @lru_cache(maxsize=None)
    def representative(self, weight, length, parity, index):
        return self.polynomial(self.vector(weight,length,parity,index))

    def predecessor(self, direction):
        parent = list(self.weight)
        parent[direction] -= 1
        return tuple(parent)

    @lru_cache(maxsize=None)
    def translation(self, direction, length, parity, index):
        if direction not in (0,1) or not self.weight[direction]:
            raise ValueError('Invalid translation direction')
        terms = []
        for word,c in self.vector(self.predecessor(direction),length,parity,index):
            for i,tr in enumerate(word):
                for j,letter in enumerate(tr):
                    raised = list(letter)
                    raised[direction] += 1
                    changed = tr[:j]+(tuple(raised),)+tr[j+1:]
                    terms.append((word[:i]+(changed,)+word[i+1:], c*raised[direction]))
        return self.polynomial(terms)

    def selected_vector(self, recipe, length, parity):
        if len(recipe)==2:
            direction,index = recipe
            return self.translation(direction,length,parity,index)
        left,y,p,i,right,z,s,j = recipe
        if (not any(left) or not any(right) or tuple(a+b for a,b in zip(left,right,strict=True))!=self.weight
                or y+z!=length or p*s!=parity):
            raise ValueError('Incorrect product coordinates')
        return multiply(self.representative(tuple(left),y,p,i),self.representative(tuple(right),z,s,j),self.odd)

    def monomial(self, packed, width, length):
        even, odd = packed
        labels = []
        for i in range(len(self.variables)):
            power = even % (1<<width)
            bit = odd % 2
            if (power and i in self.odd) or (bit and i not in self.odd):
                raise ValueError('A selected coefficient has incorrect Grassmann parity')
            labels.extend([i]*(power+bit))
            even >>= width
            odd >>= 1
        if even or odd or len(labels)!=length:
            raise ValueError('Coefficient falls outside the charge sector')
        degrees = [(a,b,*(int(k in s) for k in range(3))) for (a,b,s),_ in (self.variables[i] for i in labels)]
        if tuple(map(sum,zip(*degrees,strict=True))) != self.weight:
            raise ValueError('Coefficient has a different charge')
        return tuple(labels)

    def translation_bounds(self, length, parity, functionals, prime):
        parents = {d:self.sector(self.predecessor(d),length,parity)[1]
                   for d in (0,1) if self.weight[d]}
        images = []
        for d,parent in parents.items():
            for j in range(parent['cohomology']):
                polynomial = self.translation(d,length,parity,j)
                images.append([polynomial.get(m,0)%prime for m in functionals])
        lower = nmod_mat(images,prime).rank() if images else 0
        syzygies = 0
        if len(parents)==2:
            common = tuple(a-int(i<2) for i,a in enumerate(self.weight))
            count = self.sector(common,length,parity)[1]['cohomology']
            relations = fmpq_mat(len(images),count)
            offset = 0
            for d,parent in parents.items():
                for (direction,i), coords in parent['translations']:
                    if direction==1-d:
                        for j,value in enumerate(coords):
                            relations[offset+j,i] = (1-2*d)*fmpq(value)
                offset += parent['cohomology']
            syzygies = relations.rank()
        return lower, len(images)-syzygies, syzygies


def review(repository,base,schur,record):
    native(repository)
    n, w, prime = record['colours'], tuple(record['weight']), record['prime']
    if (prime!=1000003 or record['base_sha256']!=sha256(base.read_bytes()).hexdigest()
            or record['schur_sha256']!=sha256(schur.read_bytes()).hexdigest()):
        raise ValueError('Input pins or coefficient field differ')
    table = json.loads(schur.read_bytes())
    if table['colours']!=n or table['maximum']<sum(w):
        raise ValueError('Incorrect Taylor input')
    layer = table['degrees'][sum(w)]
    shapes, weights = coefficients(sum(w),repository)
    if shapes!=list(map(tuple,layer['diagrams'])):
        raise ValueError('The independent Taylor diagrams differ')
    native_dims = {}
    for i,(y,p) in enumerate(layer['coordinates']):
        native_dims[y,p] = tuple(sum(c*row[5*i+j] for c,row in zip(weights[w],layer['multiplicities'],strict=True))
                                 for j in (2,4))
    flavours = [i for i,x in enumerate(w[2:]) if x]
    letters = [(a,b,s) for a in range(w[0]+1) for b in range(w[1]+1) for k in range(len(flavours)+1)
               for s in combinations(flavours,k) if (a,b,s)!=(0,0,())]
    if [(a,b,tuple(s)) for a,b,s in record['letters']]!=letters or record['exponent_bits']!=(1+sum(w)).bit_length():
        raise ValueError('The archived coordinate labels differ from the native variables')
    results = []
    with ZipFile(base) as archive:
        check = CoordinateCheck(archive,n,w,letters)
        for row in record['nonzero_sectors']:
            y,p = row['length'],row['parity']
            h,products = native_dims.pop((y,p))
            keys = [check.monomial(x,record['exponent_bits'],y) for x in row['coordinate_monomials']]
            if (row['cohomology']!=h or row['cartan_lower']!=h or row['products']!=products
                    or len(row['basis'])!=len(keys) or len(set(keys))!=h
                    or sum(len(s)==8 for s in row['basis'])!=products):
                raise ValueError('Incorrect dimension or product witnesses')
            cols = []
            for recipe in row['basis']:
                value = check.selected_vector(recipe,y,p)
                cols.append([value.get(key,0)%prime for key in keys])
            det = int(nmod_mat(cols,prime).det())
            lo,hi,relations = check.translation_bounds(y,p,keys,prime)
            if (not det or det!=row['determinant'] or lo!=hi or lo!=row['translations']
                    or products+lo-h!=row['intersection']):
                raise ArithmeticError(('Independent determinant or translation bounds differ',w,y,p,lo,hi))
            results.append(dict(length=y,parity=p,cohomology=h,products=products,translations=lo,
                                commuting_translation_relations=relations,determinant=det))
    if any(h or p for h,p in native_dims.values()) or record['registered_blocks']!=2*(sum(w)+1):
        raise ValueError('The certificate omitted a nonzero sector')
    return results


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('repository','base','schur','certificate'):
        parser.add_argument('--'+key,type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    report = review(a.repository.resolve(),a.base,a.schur,json.loads(a.certificate.read_bytes()))
    a.out.write_text(json.dumps(report,indent=2)+'\n')
