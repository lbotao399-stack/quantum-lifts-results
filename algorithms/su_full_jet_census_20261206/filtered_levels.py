"""Compute the native quantum differential on complete finite-colour full-jet levels."""
import argparse
from collections import Counter
from functools import cached_property, lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from flint import fmpq_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'charge_fibre_discovery_20261205'))
from cochains import as_word, pivots
from filtered import columns, join, packed, spectral_pages, sub, unpacked
from pipeline import frame, grade_chain
from review import classical
from low_levels import save


class Space:
    def __init__(self, row):
        self.words = list(map(as_word, row.get('words', [])))
        self.index = {w:i for i,w in enumerate(self.words)}
        self.basis = row.get('finite_basis', [])
        self.pi = unpacked(row['finite_quotient']) if row else fmpq_mat(0,0)
        if row:
            reps = [unpacked(s['class_representatives']) for s in row['sectors']]
            self.classes = self.pi * join(*reps)
            self.parities = [s['parity'] for s,m in zip(row['sectors'],reps,strict=True) for _ in range(m.ncols())]
        else:
            self.classes = fmpq_mat(0,0)
            self.parities = []
        self.y_dimension = len(self.basis)
        self.classical = unpacked(row['classical_differential']) if row else None


    @cached_property
    def conjugation(self):
        from su_trace_adapter_v1 import conjugate_word
        size = len(self.basis)
        result = fmpq_mat(size,size)
        for i,b in enumerate(self.basis):
            sign, partner = conjugate_word(self.words[b])
            j = self.index[partner]
            for k in range(size):
                result[k,i] = sign*self.pi[k,j]
        return result


def parity_projection(space, matrix, parities):
    conjugate = space.conjugation*matrix
    for j,p in enumerate(parities):
        if p == -1:
            for i in range(matrix.nrows()):
                conjugate[i,j] = -conjugate[i,j]
    return (matrix+conjugate)/2


def action(source, target, n, order, implementation):
    from su_quantum_integer_v1 import act, reference
    from su_trace_adapter_v1 import canonical

    if not order and implementation == 'native' and source.classical is not None:
        formal = source.classical
    else:
        formal = fmpq_mat(len(target.words), len(source.words))
        for j,w in enumerate(source.words):
            if order == 0:
                expr = classical(w)
            elif sum(map(len,w)) <= order:
                continue
            else:
                operation = act if implementation == 'native' else reference
                expr = canonical(operation({w:1},order,n))
            for term,c in expr.items():
                formal[target.index[term],j] = str(c)
        if not order and source.classical is not None and formal != source.classical:
            raise ArithmeticError('The literal classical differential differs from its certificate')
    projected = target.pi*formal
    finite = columns(projected, source.basis)
    if finite*source.pi != projected:
        raise ArithmeticError(('A quantum action fails finite-colour descent',n,order))
    return finite


def diagonal_preimage(matrix, rhs):
    result = fmpq_mat(matrix.ncols(), rhs.ncols())
    if not rhs:
        return result
    chosen = pivots(matrix)
    basis = columns(matrix,chosen)
    rows = pivots(basis.transpose())
    if chosen:
        coeff = sub(basis,rows,range(len(chosen))).solve(sub(rhs,rows,range(rhs.ncols())))
        if basis*coeff == rhs:
            for i,j in enumerate(chosen):
                for k in range(rhs.ncols()):
                    result[j,k] = coeff[i,k]
            return result
    return None


def total_map(degree, maps, charges, limits):
    ng = len(charges)
    matrix = fmpq_mat(limits[degree+1][-1],limits[degree][-1])
    for g in range(ng):
        for k in range(ng-g):
            block = maps.get((g,degree,k))
            if block is None:
                continue
            for i in range(block.nrows()):
                for j in range(block.ncols()):
                    matrix[limits[degree+1][g+k]+i,limits[degree][g]+j] = block[i,j]
    return matrix


def check_rank_increments(maps, limits, final_page, order, ng):
    for sector in final_page['spaces']:
        g,d = sector['grade'],sector['degree']
        start,stop = max(0,g+1-order),min(ng,g+order)
        width = limits[d][g+1]-limits[d][g]
        rr = range(limits[d+1][g],limits[d+1][stop])
        cc = range(limits[d][g],limits[d][stop])
        tail = range(limits[d][g+1],limits[d][stop])
        parents = range(limits[d-1][start],limits[d-1][g+1])
        z = width-sub(maps[d],rr,cc).rank()+sub(maps[d],rr,tail).rank()
        b = sub(maps[d-1],range(limits[d][start],limits[d][g+1]),parents).rank()
        b -= sub(maps[d-1],range(limits[d][start],limits[d][g]),parents).rank()
        if (z,b,z-b)!=(sector['cycles'],sector['boundaries'],sector['classes']):
            raise ArithmeticError('Independent coupled and incoming ranks disagree')


def charge_column(archive, n, charges, implementation):
    empty = Space({})
    ng = len(charges)
    spaces, maps, saved, corrected = {}, {}, [], []
    for g,w in enumerate(charges):
        name = f'su{n}/'+'-'.join(map(str,w))+'.json'
        r = json.loads(archive.read(name))
        if r['weight'] != list(w):
            raise ValueError('Classical certificate charge mismatch')
        for row in r['rows']:
            spaces[g,g+row['length']] = Space(row)
    for (g,d),source in sorted(spaces.items()):
        for k in range(ng-g):
            target = spaces.get((g+k,d+1),empty)
            matrix = action(source,target,n,k,implementation)
            if matrix and target.conjugation*matrix != matrix*source.conjugation:
                raise ArithmeticError('The conjugation action does not commute with the native map')
            if k == 0 and (matrix*source.classes or
                           parity_projection(source,source.classes,source.parities) != source.classes):
                raise ArithmeticError('A supplied classical representative fails closure or parity')
            maps[g,d,k] = matrix
            if k:
                saved.append(dict(grade=g,length=d-g,order=k,finite=packed(matrix)))
    for (g,d), source in spaces.items():
        for k in range(ng-g):
            target = spaces.get((g+k,d+2),empty)
            square = fmpq_mat(target.y_dimension, source.y_dimension)
            for j in range(k+1):
                other = maps.get((g+j,d+1,k-j))
                if other is not None:
                    square += other*maps[g,d,j]
            if square:
                i,j = next((i,j) for i in range(square.nrows()) for j in range(square.ncols()) if square[i,j])
                raise ArithmeticError(('Nonzero coefficient of the squared finite differential', n, charges, g, d, k, i, j, str(square[i,j])))
    complete = True
    for (g,d), source in sorted(spaces.items()):
        if not source.classes.ncols():
            continue
        lifts = [source.classes]
        for k in range(1,ng-g):
            target = spaces.get((g+k,d+1),empty)
            domain = spaces.get((g+k,d),empty)
            rhs = fmpq_mat(target.y_dimension, source.classes.ncols())
            for j, v in enumerate(lifts):
                block = maps.get((g+j,d,k-j))
                if block is not None:
                    rhs -= block*v
            diagonal = maps.get((g+k,d,0),fmpq_mat(target.y_dimension,domain.y_dimension))
            answer = diagonal_preimage(diagonal,rhs)
            if answer is None:
                complete = False
                break
            if answer:
                answer = parity_projection(domain,answer,source.parities)
            if diagonal*answer != rhs:
                raise ArithmeticError('The parity-projected correction fails its coupled equation')
            lifts.append(answer)
        if not complete:
            break
        corrected.append(dict(grade=g,length=d-g,classes=source.classes.ncols(),corrections=[packed(v) for v in lifts[1:]]))
    totals = dict(classical=sum(v.classes.ncols() for v in spaces.values()),
                  raw_ranks=[sum(m.rank() for (g,d,j),m in maps.items() if j==k) for k in range(1,ng)])
    record = dict(charges=charges, quantum=saved, totals=totals)
    if complete:
        # Lifts for a complete basis at every grade exclude all incoming maps as well.
        record['lifts'] = corrected
        totals['permanent'] = totals['classical']
    if not complete or implementation == 'trace':
        last = sum(charges[0])
        limits = {}
        for d in range(-1,last+3):
            limits[d] = [0]
            for g in range(ng):
                limits[d].append(limits[d][-1]+spaces.get((g,d),empty).y_dimension)
        differential = {d:total_map(d,maps,charges,limits) for d in range(-1,last+2)}
        if complete:
            for d in range(-1,last+2):
                diagonals = sum(m.rank() for (g,degree,k),m in maps.items() if k==0 and degree==d)
                if differential[d].rank() != diagonals:
                    raise ArithmeticError('Total differential rank contradicts complete lifts')
        else:
            pages = spectral_pages(differential,limits,last,ng)
            for number,page in enumerate(pages,1):
                check_rank_increments(differential,limits,page,number,ng)
            record['pages'] = pages
            totals['permanent'] = sum(s['classes'] for s in pages[-1]['spaces'])
            totals['induced_ranks'] = [sum(s['outgoing_rank'] for s in page['spaces']) for page in pages[:-1]]
    return record


def run(repository, classical_archive, n, through, method, destination, verify, single_level=False):
    from frontier import blocks
    digest = frame(repository)
    import su_quantum_integer_v1 as quantum
    quantum.species_rules = lru_cache(maxsize=8192)(quantum.species_rules)
    if not 0 <= through <= 17:
        raise ValueError('A higher level can require kernels beyond order two')
    chains = sorted({(r[1],tuple(grade_chain(r[2:7])[0])) for r in blocks(n,through)
                     if not single_level or r[1] == through})
    if not chains:
        raise ValueError('No registered charge chains at this level')
    totals = Counter()
    names = []
    prior = ZipFile(verify) if verify else None
    tmp = destination.with_name(destination.name+'.writing') if destination else None
    output = ZipFile(tmp,'w') if tmp else None
    def check_record(name,obj):
        names.append(name)
        if prior and json.loads(prior.read(name)) != json.loads(json.dumps(obj)):
            raise ValueError('Archived native and recomputed records differ at '+name)
        if output:
            save(output,name,obj)
    try:
        with ZipFile(classical_archive) as archive:
            level_counts = {r['level']:r.get('cohomology',0) for r in json.loads(archive.read('levels.json'))}
            for level,w in chains:
                charges = grade_chain(w)
                if len(charges)>3:
                    raise ArithmeticError('Higher kernel required')
                result = charge_column(archive,n,charges,method)
                check_record('-'.join(map(str,w))+'.json',result)
                totals[level,'classical'] += result['totals']['classical']
                totals[level,'permanent'] += result['totals']['permanent']
                totals[level,'chains'] += 1
                for k,rank in enumerate(result['totals']['raw_ranks'],1):
                    totals[level,f'raw_Q{k}'] += rank
                for k,rank in enumerate(result['totals'].get('induced_ranks',[]),1):
                    totals[level,f'induced_d{k}'] += rank
            levels = []
            for j in sorted({l for l,w in chains}):
                if totals[j,'classical'] != level_counts[j]:
                    raise ArithmeticError('Missing a classical charge or length')
                levels.append(dict(level=j,**{k:v for (l,k),v in totals.items() if l==j}))
            scope = dict(colours=n,through=through,kernel_manifest=digest,
                         classical_sha256=sha256(classical_archive.read_bytes()).hexdigest(),levels=levels)
            if single_level:
                scope['first_level'] = through
            check_record('levels.json',scope)
            if prior and sorted(prior.namelist()) != sorted(names):
                raise ValueError('Incomplete charge-chain inventory')
    finally:
        if prior:
            prior.close()
        if output:
            output.close()
    if destination:
        tmp.replace(destination)
    print(json.dumps(dict(colours=n,through=through,chains=len(chains),
                          classical=sum(r['classical'] for r in levels),permanent=sum(r['permanent'] for r in levels))),flush=True)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository',type=Path,required=True)
    p.add_argument('--classical',type=Path,required=True)
    p.add_argument('--colours',type=int,choices=(3,4),required=True)
    levels=p.add_mutually_exclusive_group(required=True)
    levels.add_argument('--through',type=int)
    levels.add_argument('--level',type=int)
    p.add_argument('--implementation',choices=('native','trace'),required=True)
    out=p.add_mutually_exclusive_group(required=True)
    out.add_argument('--out',type=Path)
    out.add_argument('--verify',type=Path)
    args=p.parse_args()
    level = args.through if args.level is None else args.level
    run(args.repository.resolve(),args.classical,args.colours,level,args.implementation,args.out,args.verify,
        single_level=args.level is not None)
