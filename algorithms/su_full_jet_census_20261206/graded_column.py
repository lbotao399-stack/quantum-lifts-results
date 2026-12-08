"""Eliminate within a conjugation parity and keep finite trace identities local to letter content."""
from collections import Counter
from flint import fmpq, fmpq_mat

from cochains import pivots
from filtered import columns, join, kernel, packed, sub
from low_levels import dressing_images, finite_sector


HALF = fmpq(1,2)


def combine(columns, coefficients):
    result = {}
    for i,c in coefficients.items():
        for j,v in columns[i].items():
            value = result.get(j,0)+c*v
            if value:
                result[j] = value
            else:
                result.pop(j,None)
    return result


def dense(height, sparse):
    matrix = fmpq_mat(height,len(sparse))
    for j,vector in enumerate(sparse):
        for i,c in vector.items():
            matrix[i,j] = c
    return matrix


def pack_columns(height,sparse):
    entries = [(i,j,str(c)) for j,v in enumerate(sparse) for i,c in v.items()]
    entries.sort(key=lambda entry:entry[:2])
    return dict(shape=[height,len(sparse)],entries=entries)


class ParitySpace:
    def __init__(self):
        self.orbits = []
        self.selected = []
        self.project = []
        self.project_word = {}
        self.leading_rows = {}

    def append_content(self, parity, indices, reverse, project, finite_start, finite_count):
        first = len(self.orbits)
        for i in indices:
            sign,j = reverse[i]
            if j < i or (j == i and sign != parity):
                continue
            k = len(self.orbits)
            terms = {i:2} if i==j else {i:1,j:parity*sign}
            self.orbits.append(terms)
            self.leading_rows[i] = k, HALF if i==j else 1
            self.project_word[i] = k,HALF
            if i!=j:
                self.project_word[j] = k,parity*sign*HALF
        projected = [combine(project,e) for e in self.orbits[first:]]
        frame = dense(finite_count,[{i-finite_start:c for i,c in v.items()} for v in projected])
        selected = pivots(frame)
        basis = columns(frame,selected)
        rows = pivots(basis.transpose())
        coords = (sub(basis,rows,range(len(rows))).solve(sub(frame,rows,range(frame.ncols())))
                  if rows else fmpq_mat(0,frame.ncols()))
        if basis*coords != frame:
            raise ArithmeticError('A letter-content parity quotient does not span its colour space')
        start = len(self.selected)
        self.project.extend({start+i:coords[i,j] for i in range(len(rows)) if coords[i,j]}
                            for j in range(coords.ncols()))
        self.selected.extend(first+i for i in selected)

    def eigen_coordinates(self, vector):
        coords = {k:c*factor for i,c in vector.items() if i in self.leading_rows
                  for k,factor in [self.leading_rows[i]]}
        if combine(self.orbits,coords)!=vector:
            raise ArithmeticError('Classical action has left its charge-conjugation subspace')
        return coords

    def project_expression(self, word_coordinates):
        coefficients = Counter()
        for i,c in word_coordinates.items():
            if i in self.project_word:
                j,scale = self.project_word[i]
                coefficients[j] += scale*c
        return combine(self.project,coefficients)


class TraceSpace:
    def __init__(self,su,n,w,y,dims,colour_method="antisymmetrizer"):
        from fortuity.full.letters import is_ferm
        from fortuity.full.wordenum import multitraces_with_content
        from g2_full_classical_screen_v1 import contents

        formal, finite = (sum(t[j] for t in dims) for j in (0,1))
        self.words, self.basis, self.projection, reverse = [],[],[],[]
        self.parities = {p:ParitySpace() for p in (-1,1)}
        for content in (sorted(contents(w,y)) if y else [()]) if formal else ():
            words = sorted(multitraces_with_content(content,y)) if content else [()]
            if not words:
                continue
            first, start = len(self.words),len(self.basis)
            self.words.extend(words)
            lookup = {v:first+i for i,v in enumerate(words)}
            reverse.extend((sign,lookup[partner]) for sign,partner in map(su.conjugate_word,words))
            if formal == finite:
                selected = range(len(words))
                self.projection.extend({start+j:1} for j in selected)
            else:
                counts = Counter(content)
                labels = {l:i for i,l in enumerate(sorted(counts))}
                shape = tuple((is_ferm(l),counts[l]) for l in labels)
                named = tuple(tuple(tuple(labels[l] for l in tr) for tr in v) for v in words)
                selected, coords = finite_sector(n,shape,named,colour_method)
                self.projection.extend({start+i:fmpq(c) for i,c in enumerate(row) if c!='0'} for row in coords)
            self.basis.extend(first+j for j in selected)
            for p,parity in self.parities.items():
                parity.append_content(p,range(first,len(self.words)),reverse,self.projection,start,len(selected))
        self.index = {word:i for i,word in enumerate(self.words)}
        for p,expected in zip((-1,1),dims,strict=True):
            f=self.parities[p]
            if (len(f.orbits),len(f.selected))!=tuple(expected):
                raise ArithmeticError('The separated stable and finite parities differ from the character')
        if len(self.index)!=formal or len(self.basis)!=finite:
            raise ArithmeticError('The trace frame has an incorrect dimension')


def derivatives(su,space,target):
    raw = [{target.index[v]:c for v,c in su.differential({w:1}).items()} for w in space.words]
    result={}
    for p,origin in space.parities.items():
        after=target.parities[p]
        stable=[after.eigen_coordinates(combine(raw,e)) for e in origin.orbits]
        projected=[combine(after.project,v) for v in stable]
        finite=[projected[i] for i in origin.selected]
        if any(combine(finite,v)!=f for v,f in zip(origin.project,projected,strict=True)):
            raise ArithmeticError('A finite-colour identity fails under the separated differential')
        result[p]=stable,finite
    return raw,result


def class_duals(boundaries, reps):
    h=reps.ncols();left=fmpq_mat(h,reps.nrows())
    if h:
        combined=join(boundaries,reps);rows=pivots(combined.transpose())
        if len(rows)!=combined.ncols():
            raise ArithmeticError('Boundary and cohomology columns are dependent')
        rhs=fmpq_mat(len(rows),h)
        for k in range(h):rhs[boundaries.ncols()+k,k]=1
        selected=sub(combined,rows,range(len(rows))).transpose().solve(rhs)
        for i,row in enumerate(rows):
            for k in range(h):left[k,row]=selected[i,k]
    return left


def sector(su,w,y,p,space,target,actions,parents,known,stable_parents):
    frame=space.parities[p]; after=target.parities[p]
    stable_image,finite_image=actions
    dimension=len(frame.selected)
    out=dense(len(after.selected),finite_image);incoming=dense(dimension,parents)
    cycles=kernel(out);boundaries=columns(incoming,pivots(incoming));b=boundaries.ncols()
    chosen=[i-b for i in pivots(join(boundaries,cycles)) if i>=b]
    reps=columns(cycles,chosen);h=len(chosen);left=class_duals(boundaries,reps)
    if h+b!=cycles.ncols() or out*incoming or left*incoming:
        raise ArithmeticError('The complete finite boundaries and cycles do not form the advertised quotient')
    full_reps=[]; expressions=[]
    for k in range(h):
        vector=combine(frame.orbits,{j:reps[i,k] for i,j in enumerate(frame.selected) if reps[i,k]})
        full_reps.append(vector); expressions.append({space.words[i]:c for i,c in vector.items()})
    full_left=[]
    for b_index in space.basis:
        v=frame.project_expression({b_index:1})
        full_left.append({k:value for k in range(h) if (value:=sum((left[k,j]*c for j,c in v.items()),0))})

    def coordinates(expression):
        full={space.index[v]:c for v,c in expression.items()}
        v=frame.project_expression(full)
        if space.parities[-p].project_expression(full) or combine(finite_image,v):
            raise ArithmeticError('A product or derivative has failed its native parity or closure')
        return left*dense(dimension,[v])

    dressing=dressing_images(su,w,y,p,known,h,coordinates)
    if h and (not stable_parents or dressing['positive_quotient'] or not any(w)):
        stable=dense(len(after.orbits),stable_image)
        on_cohomology=left*dense(dimension,frame.project)
        stable_rank=(on_cohomology*kernel(stable)).rank()
    else:
        # Every spanning product/translation has a stable lift from its verified parents.
        stable_rank=h
    record=dict(parity=p,incoming_rank=b,outgoing_rank=dimension-cycles.ncols(),cohomology=h,
                fortuitous_quotient=h-stable_rank,class_representatives=pack_columns(len(space.words),full_reps),
                nonexactness_covectors=pack_columns(h,full_left),**dressing)
    return record,expressions


def solve_column(su,n,w,counts,known,stable_parents):
    empty=[(0,0),(0,0)];last=sum(w)
    spaces={y:TraceSpace(su,n,w,y,counts.get(y,empty)) for y in range(-1,last+2)}
    ds={y:derivatives(su,spaces[y],spaces[y+1]) for y in range(-1,last+1)}
    records=[];classes={}
    for y in range(last+1):
        space=spaces[y];raw,maps=ds[y]
        if not space.words:continue
        if any(combine(raw,v) for v in ds[y-1][0]):
            raise ArithmeticError('The squared classical action is nonzero on stable traces')
        r=dict(length=y,words=space.words,finite_basis=space.basis,finite_quotient=pack_columns(len(space.basis),space.projection),
               classical_differential=pack_columns(len(spaces[y+1].words),raw),sectors=[])
        for p in (-1,1):
            data,expr=sector(su,w,y,p,space,spaces[y+1],maps[p],ds[y-1][1][p][1],known,stable_parents)
            r['sectors'].append(data)
            if expr:classes[y,p]=expr
        records.append(r)
    return records,classes
