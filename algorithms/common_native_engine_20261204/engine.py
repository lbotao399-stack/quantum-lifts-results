#!/usr/bin/env python3
"""One rational native BMN engine; only gauge data vary between runs.

All cochains at the registered native charges are enumerated. Finite-colour
relations are exact kernels of integer evaluations proved injective by an
independent Weyl-character upper bound. No sampled-zero assumption is made.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import argparse, hashlib, json, math, random, sys, time
import numpy as np
from flint import fmpq_mat, fmpz_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
VENDOR=ROOT/'algorithms/bmn_rank_certificates_20261117/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor'
sys.path.insert(0,str(VENDOR))
from fortuity.bmn import words as native

def f(v):return Fraction(str(v))
def rational(v):
    q=Fraction(v);return [q.numerator,q.denominator]
def matrix_data(m):return [[rational(f(m[i,j])) for j in range(m.ncols())] for i in range(m.nrows())]
def matrix(rows,ncols=None):
    if not rows:return fmpq_mat(0,ncols or 0)
    return fmpq_mat([[str(Fraction(x)) for x in row] for row in rows])
def write(path,data):Path(path).write_text(json.dumps(data,separators=(',',':'),sort_keys=True)+'\n')
def expr_data(expr):return [[list(map(list,w)),*rational(c)] for w,c in sorted(expr.items())]
def expr_read(data):return {tuple(tuple(t) for t in w):Fraction(n,d) for w,n,d in data}
def combine(rows,co):
    out=defaultdict(Fraction)
    for r,c in zip(rows,co):
        if c:
            for w,n in r.items():out[w]+=c*n
    return {w:n for w,n in out.items() if n}

def canonical(multi):
    out=[];co=1
    for tr in multi:
        sign,tr=native.canon_word(tr)
        if not sign:return 0,None
        out.append(tr);co*=sign
    sign,w=native.canon_multi(out)
    return co*sign,w

@lru_cache(None)
def raising_word(word,row,col):
    substitutions={col:(1,row),3+row:(-1,3+col)}
    out=Counter()
    for t,tr in enumerate(word):
        for j,l in enumerate(tr):
            if l in substitutions:
                co,replacement=substitutions[l]
                sign,w=canonical(word[:t]+(tr[:j]+(replacement,)+tr[j+1:],)+word[t+1:])
                if sign:out[w]+=sign*co
    return {w:n for w,n in out.items() if n}

def raising(expr,row,col):
    out=Counter()
    for w,n in expr.items():
        for v,c in raising_word(w,row,col).items():out[v]+=n*c
    return {w:n for w,n in out.items() if n}

def stable_basis(theta,spin):
    words=sorted(set(native.words_of_sector((spin,)+tuple(theta),sum(theta))))
    graded=defaultdict(list)
    for w in words:graded[sum(native.nferm(t) for t in w)].append(w)
    result={};formal={}
    for degree,ws in sorted(graded.items()):
        eq=[{(root,v):n for root in (0,1) for v,n in raising_word(w,root,root+1).items()} for w in ws]
        keys=sorted({v for e in eq for v in e});ids={v:i for i,v in enumerate(keys)}
        a=fmpz_mat(len(keys),len(ws))
        for j,e in enumerate(eq):
            for v,n in e.items():a[ids[v],j]=n
        ker,count=a.nullspace();rows=[]
        for j in range(count):
            co=[int(ker[i,j]) for i in range(len(ws))]
            g=math.gcd(*co)
            if next(n for n in co if n)<0:g=-g
            rows.append({w:Fraction(n//g) for w,n in zip(ws,co) if n})
        assert all(not raising(r,0,1) and not raising(r,1,2) for r in rows)
        result[degree]=rows;formal[degree]=dict(oriented_words=len(ws),highest_words=len(rows))
    return result,formal

@lru_cache(None)
def partitions(n,maximum=None):
    if n==0:return ((),)
    maximum=n if maximum is None else maximum
    return tuple((a,)+p for a in range(min(n,maximum),0,-1) for p in partitions(n-a,a))

class Character:
    def __init__(self,data):
        self.roots=tuple(tuple(r) for r in data['adjoint_roots']);self.rank=data['rank'];self.order=data['weyl_order']
        zero=(0,)*self.rank;measure={zero:1}
        for root in self.roots:
            out=Counter(measure)
            for w,c in measure.items():out[tuple(a+b for a,b in zip(w,root))]-=c
            measure={w:c for w,c in out.items() if c}
        assert measure[zero]==self.order
        self.measure=measure
    @lru_cache(None)
    def invariant_cycles(self,cycles):
        char={(0,)*self.rank:1}
        for length in cycles:
            out=Counter()
            for w,c in char.items():
                out[w]+=self.rank*c
                for root in self.roots:out[tuple(a+length*b for a,b in zip(w,root))]+=c
            char=dict(out)
        total=sum(c*char.get(tuple(-x for x in w),0) for w,c in self.measure.items())
        assert total%self.order==0
        return total//self.order
    @lru_cache(None)
    def content(self,content):
        terms={():Fraction(1)}
        for letter,count in enumerate(content):
            if not count:continue
            out=defaultdict(Fraction)
            for p in partitions(count):
                denominator=math.prod(k**n*math.factorial(n) for k,n in Counter(p).items())
                co=Fraction((-1)**(count-len(p)) if native.is_ferm(letter) else 1,denominator)
                for prev,n in terms.items():out[tuple(sorted(prev+p))]+=co*n
            terms={k:n for k,n in out.items() if n}
        value=sum(co*self.invariant_cycles(cycles) for cycles,co in terms.items())
        assert value.denominator==1 and value>=0
        return int(value)
    def highest(self,theta,spin):
        answer=Counter();rho=(2,1,0)
        for p in permutations(range(3)):
            sign=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
            shifted=tuple(theta[i]+rho[i]-rho[p[i]] for i in range(3))
            for content in native.contents_of_sector((spin,)+shifted):
                answer[sum(content[3:6])]+=sign*self.content(content)
        assert all(n>=0 for n in answer.values())
        return {d:n for d,n in sorted(answer.items()) if n}

def wedge_sign(a,b):
    if a&b:return 0
    return (-1)**sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)

class Evaluation:
    def __init__(self,data,degree,seed):
        self.degree=degree;self.size=data['matrix_size'];rng=random.Random(seed)
        basis=[np.array(b,dtype=object) for b in data['matrix_basis']]
        self.fields={}
        for l in range(7):
            values={}
            for k in range(degree if native.is_ferm(l) else 1):
                m=np.zeros((self.size,self.size),dtype=object)
                for b in basis:m+=rng.randrange(-2,3)*b
                values[1<<k if native.is_ferm(l) else 0]=m
            self.fields[l]=values
        self.cache={}
    def trace(self,tr):
        if tr in self.cache:return self.cache[tr]
        values={0:np.eye(self.size,dtype=object)}
        for l in tr:
            out={}
            for a,m in values.items():
                for b,n in self.fields[l].items():
                    sign=wedge_sign(a,b)
                    if sign:
                        key=a|b
                        value=sign*(m@n)
                        out[key]=out.get(key,0)+value
            values=out
        result={mask:int(np.trace(m)) for mask,m in values.items() if np.trace(m)}
        self.cache[tr]=result;return result
    def word(self,w):
        values={0:1}
        for tr in w:
            out=Counter()
            for a,m in values.items():
                for b,n in self.trace(tr).items():
                    sign=wedge_sign(a,b)
                    if sign:out[a|b]+=sign*m*n
            values={a:n for a,n in out.items() if n}
        return values.get((1<<self.degree)-1,0)
    def expression(self,expr):return sum(c*self.word(w) for w,c in expr.items())

def pivots(a):
    r,rank=a.rref();return [next(j for j in range(r.ncols()) if r[i,j]) for i in range(rank)]

def build_block(data,theta,spin,character):
    expected=character.highest(theta,spin);stable,formal=stable_basis(theta,spin)
    blocks={};offset=0
    for degree in sorted(set(expected)|set(stable)):
        rows=stable.get(degree,[]);dimension=expected.get(degree,0)
        assert len(rows)>=dimension
        seeds=[];columns=[];chosen=[];previous_rank=0
        for trial in range(max(8,dimension*4+8)):
            if previous_rank==dimension:break
            seed=2026120400+spin*100000+degree*1000+trial
            frame=Evaluation(data,degree,seed)
            col=[frame.expression(r) for r in rows]
            candidate=matrix(list(map(list,zip(*(columns+[col])))))
            rank=candidate.rank()
            assert rank<=dimension,(data['group'],spin,degree,rank,dimension)
            if rank>previous_rank:
                columns.append(col);seeds.append(seed);previous_rank=rank
        assert previous_rank==dimension,(spin,degree,previous_rank,dimension)
        values=matrix(list(map(list,zip(*columns))) if columns else [[] for r in rows])
        chosen=pivots(values.transpose()) if dimension else []
        basis=[rows[i] for i in chosen]
        minor=matrix([[f(values[i,j]) for j in range(dimension)] for i in chosen],dimension)
        inverse=minor.inv() if dimension else fmpq_mat(0,0)
        coordinates=values*inverse
        assert coordinates.nrows()==len(rows) and coordinates.ncols()==dimension
        relations=[]
        for i in range(len(rows)):
            if i in chosen:continue
            relations.append([[i,1,1]]+[[j,*rational(-f(coordinates[i,k]))] for k,j in enumerate(chosen) if coordinates[i,k]])
        blocks[degree]=dict(dimension=dimension,formal=formal.get(degree,{}),stable=rows,basis=basis,chosen=chosen,
            seeds=seeds,minor=minor,inverse=inverse,coordinates=coordinates,relations=relations,offset=offset)
        offset+=dimension
    return dict(spin=spin,theta=list(theta),dimension=offset,blocks=blocks)

def map_between(data,source,target):
    rows=[]
    for degree,block in source['blocks'].items():
        for expression in block['basis']:
            image=native.Q_expr(expression)
            assert not native.Q_expr(image)
            assert not raising(image,0,1) and not raising(image,1,2)
            coords=[Fraction(0)]*target['dimension']
            for td,tb in target['blocks'].items():
                component={w:c for w,c in image.items() if sum(native.nferm(tr) for tr in w)==td}
                if not tb['dimension']:
                    # This highest-weight polynomial is zero by the independent character bound.
                    continue
                values=[Evaluation(data,td,seed).expression(component) for seed in tb['seeds']]
                row=matrix([values])*tb['inverse']
                for j in range(tb['dimension']):coords[tb['offset']+j]=f(row[0,j])
            rows.append(coords)
    return matrix(rows,target['dimension'])

def null_rows(a):
    # Kernel of right action on row vectors, with exact Fraction arithmetic.
    if a.nrows()==0:return fmpq_mat(0,0)
    b=a.transpose();r,rank=b.rref();ps=[next(j for j in range(r.ncols()) if r[i,j]) for i in range(rank)]
    free=[j for j in range(b.ncols()) if j not in ps];out=[]
    for j in free:
        row=[Fraction(0)]*b.ncols();row[j]=1
        for i,p in enumerate(ps):row[p]=-f(r[i,j])
        out.append(row)
    return matrix(out,b.ncols())

def run(data):
    started=time.monotonic();theta=(2,2,2);char=Character(data)
    blocks={s:build_block(data,theta,s,char) for s in range(7)}
    maps={s:map_between(data,blocks[s],blocks[s-1]) for s in range(1,7)}
    maps[0]=fmpq_mat(blocks[0]['dimension'],0)
    maps[7]=fmpq_mat(0,blocks[6]['dimension'])
    for s in range(1,7):
        composition=maps[s]*maps[s-1]
        assert not any(composition[i,j] for i in range(composition.nrows()) for j in range(composition.ncols()))
    records=[]
    for s,b in blocks.items():
        cycles=null_rows(maps[s]);incoming=maps[s+1]
        joint=fmpq_mat(incoming.nrows()+cycles.nrows(),b['dimension'])
        for i in range(incoming.nrows()):
            for j in range(b['dimension']):joint[i,j]=incoming[i,j]
        for i in range(cycles.nrows()):
            for j in range(b['dimension']):joint[incoming.nrows()+i,j]=cycles[i,j]
        selected=pivots(joint.transpose())
        representatives=[i-incoming.nrows() for i in selected if i>=incoming.nrows()]
        h=b['dimension']-maps[s].rank()-incoming.rank()
        assert len(representatives)==h
        complete_rows=[[f(joint[i,j]) for j in range(b['dimension'])] for i in selected]
        representative_positions=[k for k,i in enumerate(selected) if i>=incoming.nrows()]
        for j in range(b['dimension']):
            unit=[Fraction(int(i==j)) for i in range(b['dimension'])]
            if matrix(complete_rows+[unit],b['dimension']).rank()>len(complete_rows):complete_rows.append(unit)
        assert len(complete_rows)==b['dimension']
        inverse=matrix(complete_rows,b['dimension']).inv() if b['dimension'] else fmpq_mat(0,0)
        duals=[[f(inverse[j,k]) for j in range(b['dimension'])] for k in representative_positions]
        dual_matrix=matrix(duals,b['dimension'])
        annihilation=incoming*dual_matrix.transpose()
        assert not any(annihilation[i,j] for i in range(annihilation.nrows()) for j in range(annihilation.ncols()))
        records.append(dict(spin=s,length=sum(theta)-s,dimension=b['dimension'],outgoing_rank=maps[s].rank(),incoming_rank=incoming.rank(),cohomology_dimension=h,
            map=matrix_data(maps[s]),cycles=matrix_data(cycles),cohomology_representative_rows=representatives,full_cohomology_duals=matrix_data(dual_matrix),
            graded_blocks=[dict(fermion_degree=d,dimension=x['dimension'],formal=x['formal'],stable_basis=[expr_data(e) for e in x['stable']],
                native_basis_indices=x['chosen'],evaluation_seeds=x['seeds'],evaluation_minor=matrix_data(x['minor']),
                complete_finite_coordinates=matrix_data(x['coordinates']),complete_relation_basis=x['relations']) for d,x in b['blocks'].items()]))
    return dict(schema='common-native-complex-v1',group=data['group'],coefficient_field='Q',normalization='Repository BMN QLET unchanged; defining matrix traces unchanged',
        theta=list(theta),dotted_degrees=[0,0],level=12,gauge_data=data,records=records,
        completeness='Exact Weyl-character dimensions equal rational evaluation rank at every fermion degree. Hence every stored evaluation frame is injective on the entire native highest-weight space and its kernel on the complete stable trace basis is precisely the full finite-colour relation space.',
        native_rule_sha256=hashlib.sha256(Path(native.__file__).read_bytes()).hexdigest(),seconds=time.monotonic()-started)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--group',required=True);args=parser.parse_args()
    gauge=json.loads((HERE/'gauge-data.json').read_text())[args.group]
    output=run(gauge);write(HERE/(args.group+'-complex.json'),output)
    print(json.dumps({k:v for k,v in output.items() if k not in ('records','gauge_data')}))
    print([(r['spin'],r['dimension'],r['outgoing_rank'],r['incoming_rank'],r['cohomology_dimension']) for r in output['records']])
