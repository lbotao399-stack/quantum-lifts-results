"""One exact native invariant/cohomology engine, independent of the gauge name.

The only group-dependent input is the defining realization plus root/Cartan data.
No cohomology dimension or differential matrix is stored as an expected answer.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial
from flint import fmpq_mat


def rat(x):
    return Fraction(str(x))


def matrix(rows, ncols=None):
    if not rows:
        return fmpq_mat(0, 0 if ncols is None else ncols)
    return fmpq_mat([[str(x) for x in row] for row in rows])


def kernel(rows, ncols):
    reduced, rank = matrix(rows, ncols).rref()
    pivots = [next(j for j in range(ncols) if reduced[i,j]) for i in range(rank)]
    answer = []
    for free in range(ncols):
        if free in pivots:
            continue
        v = [Fraction(0)]*ncols
        v[free] = Fraction(1)
        for i, pivot in enumerate(pivots):
            v[pivot] = -rat(reduced[i,free])
        answer.append(v)
    return answer


def mm(a, b):
    n = len(a)
    return [[sum(a[i][k]*b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def bracket(a, b):
    ab, ba = mm(a,b), mm(b,a)
    return [[ab[i][j]-ba[i][j] for j in range(len(a))] for i in range(len(a))]


def fermion(letter):
    return len(letter[2]) % 2 == 0


def native_weight(letter):
    a, b, subset = letter
    return tuple(int(i in subset) for i in range(3))+(a,b)


@lru_cache(None)
def q_letter(letter):
    """The existing Taylor Q_letter formula, with its coefficients unchanged."""
    a,b,subset = letter
    output = []
    for aa in range(a+1):
        for bb in range(b+1):
            for count in range(len(subset)+1):
                for left in combinations(subset,count):
                    right = tuple(x for x in subset if x not in left)
                    x,y = (aa,bb,left),(a-aa,b-bb,right)
                    if not (left or aa+bb) or not (right or a-aa+b-bb):
                        continue
                    inversions = sum(i>j for i in left for j in right)
                    coefficient = (-1)**(len(subset)+((len(left)+1)%2)*(len(right)%2)+inversions)
                    output.append((coefficient,x,y))
    # The full ordered pair sum is a Lie-valued graded commutator.
    coefficients = defaultdict(int)
    for coefficient,x,y in output:
        coefficients[x,y] += coefficient
    for (x,y), coefficient in coefficients.items():
        assert coefficients[y,x] == -(-1)**(fermion(x)*fermion(y))*coefficient
    return tuple(output)


def canonical_monomial(variables):
    odd = [v for v in variables if fermion(v[0])]
    if len(odd) != len(set(odd)):
        return 0,()
    sign = (-1)**sum(a>b for i,a in enumerate(odd) for b in odd[i+1:])
    return sign,tuple(sorted(variables))


def canonical_trace(word):
    if len(word)<2:
        return 0,()
    orientations = []
    for i in range(len(word)):
        sign = (-1)**(sum(map(fermion,word[:i]))*sum(map(fermion,word[i:])))
        orientations.append((word[i:]+word[:i],sign))
    first = min(w for w,_ in orientations)
    signs = {s for w,s in orientations if w==first}
    return (next(iter(signs)),first) if len(signs)==1 else (0,())


def canonical_multi(words):
    coefficient=1
    traces=[]
    for word in words:
        sign,w=canonical_trace(tuple(word))
        if not sign:return 0,()
        coefficient*=sign
        traces.append(w)
    odd=[w for w in traces if sum(map(fermion,w))%2]
    if len(odd)!=len(set(odd)):return 0,()
    coefficient*=(-1)**sum(a>b for i,a in enumerate(odd) for b in odd[i+1:])
    return coefficient,tuple(sorted(traces))


def partitions(n, minimum=1):
    if n==0:
        yield ()
    for first in range(minimum,n+1):
        for rest in partitions(n-first,first):
            yield (first,)+rest


def cycle_terms(count, odd):
    for parts in partitions(count):
        types=Counter(parts)
        denominator=1
        for length,multiplicity in types.items():
            denominator*=length**multiplicity*factorial(multiplicity)
        sign=(-1)**(count-len(parts)) if odd else 1
        yield parts,Fraction(sign,denominator)


def add_poly(output, expression, coefficient=1):
    for monomial,value in expression.items():
        output[monomial]+=coefficient*value


def clean(expression):
    return {key:value for key,value in expression.items() if value}


class Engine:
    def __init__(self, data):
        self.data=data
        self.basis=data['basis']
        self.dimension=len(self.basis)
        self.matrix_size=len(self.basis[0])
        self.gram=[[trace(mm(a,b)) for b in self.basis] for a in self.basis]
        self.inverse=matrix(self.gram).inv()
        assert matrix([[x for row in a for x in row] for a in self.basis]).rank()==self.dimension
        assert all(trace(a)==0 for a in self.basis)
        self.products={(a,b):mm(self.basis[a],self.basis[b])
                       for a,b in product(range(self.dimension),repeat=2)}
        self.triple={(a,b,c):sum(self.products[a,b][i][j]*self.basis[c][j][i]
                               for i in range(self.matrix_size) for j in range(self.matrix_size))
                     for a,b,c in product(range(self.dimension),repeat=3)}
        self.structure={}
        checks=0
        for a,b in product(range(self.dimension),repeat=2):
            comm=bracket(self.basis[a],self.basis[b])
            coefficients=self.coordinates(comm)
            assert self.reconstruct(coefficients)==comm
            self.structure[a,b]=[(i,c) for i,c in enumerate(coefficients) if c]
            checks+=1
        self.controls={'exact_lie_closure_checks':checks,
                       'trace_form_rank':matrix(self.gram).rank(),
                       'trace_form_determinant':str(matrix(self.gram).det())}
        self.controls.update(data['construction_checks'])
        self.controls['root_spaces']=self.certify_root_spaces()
        self.measure=self.weyl_measure()

    def coordinates(self, a):
        pairings=[trace(mm(b,a)) for b in self.basis]
        return [sum(rat(self.inverse[i,j])*pairings[j] for j in range(self.dimension))
                for i in range(self.dimension)]

    def reconstruct(self, coefficients):
        return [[sum(c*a[i][j] for c,a in zip(coefficients,self.basis))
                 for j in range(self.matrix_size)] for i in range(self.matrix_size)]

    def adjoint(self, a):
        columns=[self.coordinates(bracket(a,b)) for b in self.basis]
        return [list(row) for row in zip(*columns)]

    def certify_root_spaces(self):
        rank=self.data['rank']
        d=self.dimension
        cartan=self.data['cartan']
        assert len(cartan)==rank
        for a in cartan:
            assert self.reconstruct(self.coordinates(a))==a
        assert all(not any(x for row in bracket(a,b) for x in row)
                   for a,b in product(cartan,repeat=2))
        operators=[self.adjoint(a) for a in cartan]
        weights=[(0,)*rank]+[tuple(x) for x in self.data['roots']]
        dimensions=[]
        for weight in weights:
            equations=[]
            if self.data['root_eigenvalues']=='real':
                for a,w in zip(operators,weight):
                    equations.extend([[a[i][j]-int(i==j)*w for j in range(d)] for i in range(d)])
                dimension=d-matrix(equations).rank()
            else:
                # Kernel over Q(i), represented as paired real/imaginary Q equations.
                for a,w in zip(operators,weight):
                    equations.extend([list(a[i])+[w*int(i==j) for j in range(d)] for i in range(d)])
                    equations.extend([[-w*int(i==j) for j in range(d)]+list(a[i]) for i in range(d)])
                rational_dimension=2*d-matrix(equations).rank()
                assert rational_dimension%2==0
                dimension=rational_dimension//2
            assert dimension==(rank if not any(weight) else 1),(self.data['name'],weight,dimension)
            dimensions.append({'weight':list(weight),'dimension':dimension})
        assert sum(x['dimension'] for x in dimensions)==d
        return dimensions

    def weyl_measure(self):
        rank=self.data['rank']
        output={(0,)*rank:1}
        for root in self.data['roots']:
            new=defaultdict(int,output)
            for weight,coefficient in output.items():
                new[tuple(a+b for a,b in zip(weight,root))]-=coefficient
            output=clean(new)
        assert output[(0,)*rank]==self.data['weyl_order']
        return output

    @lru_cache(None)
    def invariant_trace(self, cycles):
        rank=self.data['rank']
        character={(0,)*rank:1}
        for length in cycles:
            new=defaultdict(int)
            for weight,coefficient in character.items():
                new[weight]+=rank*coefficient
                for root in self.data['roots']:
                    new[tuple(a+length*b for a,b in zip(weight,root))]+=coefficient
            character=dict(new)
        numerator=sum(coefficient*character.get(tuple(-x for x in weight),0)
                      for weight,coefficient in self.measure.items())
        assert numerator%self.data['weyl_order']==0
        return numerator//self.data['weyl_order']

    def invariant_dimension(self, content):
        cycles={():Fraction(1)}
        for letter,count in Counter(content).items():
            new=defaultdict(Fraction)
            for previous,coefficient in cycles.items():
                for parts,weight in cycle_terms(count,fermion(letter)):
                    new[tuple(sorted(previous+parts))]+=coefficient*weight
            cycles=dict(new)
        answer=sum(coefficient*self.invariant_trace(parts) for parts,coefficient in cycles.items())
        assert answer.denominator==1 and answer>=0
        return int(answer)

    def contents(self, charges):
        theta=charges[:3]
        da,db=charges[3:]
        letters=[]
        for a,b in product(range(da+1),range(db+1)):
            for size in range(4):
                for subset in combinations(range(3),size):
                    letter=(a,b,subset)
                    if (subset or a+b) and all(x<=y for x,y in zip(native_weight(letter),charges)):
                        letters.append(letter)
        letters.sort()
        answer=[]
        def visit(start, remaining, selected):
            if not any(remaining):
                answer.append(tuple(selected));return
            for i in range(start,len(letters)):
                weight=native_weight(letters[i])
                if all(x<=y for x,y in zip(weight,remaining)):
                    visit(i,tuple(y-x for x,y in zip(weight,remaining)),selected+[letters[i]])
        visit(0,tuple(charges),[])
        return letters,sorted(answer,key=lambda c:(len(c),c))

    def trace_candidates(self, content):
        found=set()
        for order in set(permutations(content)):
            for sizes in partitions(len(content),2):
                start=0;words=[]
                for size in sizes:
                    words.append(order[start:start+size]);start+=size
                sign,multi=canonical_multi(words)
                if sign:found.add(multi)
        return sorted(found)

    @lru_cache(None)
    def trace_tensor(self, colours):
        if len(colours)==2:return self.gram[colours[0]][colours[1]]
        if len(colours)==3:return self.triple[colours]
        if not colours:return self.matrix_size
        a=self.basis[colours[0]]
        for colour in colours[1:]:a=mm(a,self.basis[colour])
        return trace(a)

    def evaluate(self, multi):
        letters=[letter for word in multi for letter in word]
        output=defaultdict(Fraction)
        for colours in product(range(self.dimension),repeat=len(letters)):
            coefficient=1;start=0
            for word in multi:
                coefficient*=self.trace_tensor(colours[start:start+len(word)])
                start+=len(word)
                if not coefficient:break
            if coefficient:
                sign,monomial=canonical_monomial(tuple(zip(letters,colours)))
                if sign:output[monomial]+=sign*coefficient
        return clean(output)

    def basis_for_content(self, content):
        expected=self.invariant_dimension(content)
        candidates=self.trace_candidates(content)
        vectors=[self.evaluate(multi) for multi in candidates]
        components=sorted(set().union(*(v.keys() for v in vectors))) if vectors else []
        rows=[[v.get(c,0) for c in components] for v in vectors]
        if candidates:
            reduced,rank=matrix(rows).transpose().rref()
            selected=[next(j for j in range(len(candidates)) if reduced[i,j]) for i in range(rank)]
        else:
            rank=0;selected=[]
        assert rank==expected,('unsupported incomplete trace span',self.data['name'],content,rank,expected)
        basis=[candidates[i] for i in selected]
        basis_vectors=[vectors[i] for i in selected]
        relations=kernel(list(map(list,zip(*rows))) if rows else [],len(candidates))
        for relation in relations:
            residual=defaultdict(Fraction)
            for coefficient,v in zip(relation,vectors):add_poly(residual,v,coefficient)
            assert not clean(residual)
        return {'content':content,'expected_dimension':expected,'candidates':candidates,
                'basis':basis,'vectors':basis_vectors,'relations':relations,
                'component_count':len(components)}

    @lru_cache(None)
    def q_component(self, variable):
        letter,colour=variable
        output=defaultdict(Fraction)
        # Half the ordered matrix-product sum equals the bracket sum because the
        # native coefficients obey the graded antisymmetry checked in q_letter.
        for coefficient,left,right in q_letter(letter):
            for a,b in product(range(self.dimension),repeat=2):
                for c,f in self.structure[a,b]:
                    if c!=colour:continue
                    sign,monomial=canonical_monomial(((left,a),(right,b)))
                    if sign:output[monomial]+=Fraction(coefficient,2)*f*sign
        return clean(output)

    def differential(self, expression):
        output=defaultdict(Fraction)
        for monomial,coefficient in expression.items():
            prefix=0
            for i,variable in enumerate(monomial):
                for replacement,value in self.q_component(variable).items():
                    sign,canonical=canonical_monomial(monomial[:i]+replacement+monomial[i+1:])
                    if sign:output[canonical]+=coefficient*value*sign*(-1)**prefix
                prefix+=fermion(variable[0])
        return clean(output)

    def gauge_derivative(self, expression, generator):
        output=defaultdict(Fraction)
        incoming=defaultdict(list)
        for a in range(self.dimension):
            for c,value in self.structure[generator,a]:incoming[c].append((a,value))
        for monomial,coefficient in expression.items():
            for i,(letter,colour) in enumerate(monomial):
                for a,value in incoming[colour]:
                    sign,canonical=canonical_monomial(monomial[:i]+((letter,a),)+monomial[i+1:])
                    if sign:output[canonical]+=coefficient*value*sign
        return clean(output)

    def trace_differential(self, multi):
        """Independent trace-product route; the component route uses f structure constants."""
        expressions=defaultdict(int)
        previous=0
        for ti,word in enumerate(multi):
            prefix=previous
            for i,letter in enumerate(word):
                for coefficient,left,right in q_letter(letter):
                    replacement=word[:i]+(left,right)+word[i+1:]
                    sign,canonical=canonical_multi(multi[:ti]+(replacement,)+multi[ti+1:])
                    if sign:expressions[canonical]+=coefficient*sign*(-1)**prefix
                prefix+=fermion(letter)
            previous+=sum(map(fermion,word))
        output=defaultdict(Fraction)
        for expression,coefficient in expressions.items():
            if coefficient:add_poly(output,self.evaluate(expression),coefficient)
        return clean(output)

    def express(self, vector, basis):
        if not basis:
            assert not vector
            return []
        components=sorted(set().union(vector.keys(),*(v.keys() for v in basis)))
        rows=[[v.get(c,0) for c in components] for v in basis]
        reduced,rank=matrix(rows).rref()
        assert rank==len(basis)
        pivots=[next(j for j in range(len(components)) if reduced[i,j]) for i in range(rank)]
        square=matrix([[rows[j][i] for j in range(len(basis))] for i in pivots])
        coefficients=square.solve(matrix([[vector.get(components[i],0)] for i in pivots]))
        coefficients=[rat(coefficients[i,0]) for i in range(len(basis))]
        residual=defaultdict(Fraction,vector)
        for coefficient,v in zip(coefficients,basis):add_poly(residual,v,-coefficient)
        assert not clean(residual)
        return coefficients

    def run_block(self, charges):
        letters,contents=self.contents(tuple(charges))
        spaces=[self.basis_for_content(content) for content in contents]
        by_length=defaultdict(list)
        for space in spaces:
            for trace_word,vector in zip(space['basis'],space['vectors']):
                by_length[len(space['content'])].append((trace_word,vector))
        maximum=sum(charges)
        maps={}
        invariant_checks=0
        trace_checks=0
        nilpotence_checks=0
        for letter in letters:
            for colour in range(self.dimension):
                assert not self.differential(self.q_component((letter,colour)))
                nilpotence_checks+=1
        for length in range(maximum+1):
            sources=by_length[length]
            targets=by_length[length+1]
            columns=[]
            for word,vector in sources:
                for generator in range(self.dimension):
                    assert not self.gauge_derivative(vector,generator)
                    invariant_checks+=1
                image=self.differential(vector)
                assert image==self.trace_differential(word)
                trace_checks+=1
                columns.append(self.express(image,[v for _,v in targets]))
            rows=[list(x) for x in zip(*columns)] if columns else [[] for _ in targets]
            if not targets:rows=[]
            maps[length]={'rows':rows,'nrows':len(targets),'ncols':len(sources)}
        blocks=[]
        for length in range(1,maximum+1):
            sources=by_length[length]
            current=maps[length]
            previous=maps[length-1]
            rank=matrix(current['rows'],current['ncols']).rank()
            incoming=matrix(previous['rows'],previous['ncols']).rank()
            kernels=kernel(current['rows'],len(sources))
            # Choose representatives modulo the complete incoming column space.
            image_columns=[list(x) for x in zip(*previous['rows'])] if previous['rows'] else []
            span=list(image_columns)
            span_rank=matrix(span,len(sources)).rank()
            representatives=[]
            for v in kernels:
                new_rank=matrix(span+[v],len(sources)).rank()
                if new_rank>span_rank:
                    representatives.append(v);span.append(v);span_rank=new_rank
            assert len(representatives)==len(sources)-rank-incoming
            # Exact matrix nilpotence includes every incoming homogeneous direction.
            first=matrix(current['rows'],current['ncols'])
            second=matrix(previous['rows'],previous['ncols'])
            if first.nrows() and second.ncols():assert not any(x for row in (first*second).tolist() for x in row)
            blocks.append({'length':length,'dimension':len(sources),'basis':[w for w,_ in sources],
                           'Q0':current,'rank_out':rank,'rank_in':incoming,
                           'kernel_basis':kernels,'cohomology_dimension':len(representatives),
                           'cohomology_representatives':representatives})
        return {'charges':list(charges),'letters':letters,'content_spaces':[
                    {k:v for k,v in space.items() if k!='vectors'} for space in spaces],
                'blocks':blocks,'controls':{'full_component_gauge_covariance_checks':invariant_checks,
                   'independent_trace_component_differential_checks':trace_checks,
                   'component_letter_nilpotence_checks':nilpotence_checks}}
