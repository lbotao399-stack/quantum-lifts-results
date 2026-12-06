"""Certify an ordinary full-jet level by exact relabelling of dotted and theta indices."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq

from low_levels import native, save, solve_column
from review_low_levels import as_word, check_column


PERMUTATIONS = tuple(product(permutations(range(2)), permutations(range(3))))


def rename_weight(w, dotted, theta):
    result = [0]*5
    for i,j in enumerate(dotted):
        result[j] = w[i]
    for i,j in enumerate(theta):
        result[j+2] = w[i+2]
    return tuple(result)


def dominant(w):
    return tuple(sorted(w[:2],reverse=True)+sorted(w[2:],reverse=True))


@lru_cache(8192)
def rename_letter(letter, dotted, theta):
    a,b,t = letter
    jets = [0,0]
    jets[dotted[0]],jets[dotted[1]] = a,b
    ordered = tuple(theta[i] for i in t)
    inversions = sum(x>y for i,x in enumerate(ordered) for y in ordered[i+1:])
    return (-1)**inversions, (*jets,tuple(sorted(ordered)))


def rename_word(su, word, dotted, theta):
    sign, traces = 1, []
    for tr in word:
        result = []
        for l in tr:
            c,t = rename_letter(l,dotted,theta)
            sign *= c
            result.append(t)
        traces.append(tuple(result))
    c,result = su.canonical_multi(tuple(traces))
    if not c:
        raise ArithmeticError('A native trace vanished under an invertible relabelling')
    return sign*c,result


def check_letters(level):
    from fortuity.full.letters import Q_letter, letters_up_to
    letters = [l for l in letters_up_to(level//3,level//3) if 3*(l[0]+l[1])+2*len(l[2])<=level]
    for dotted,theta in PERMUTATIONS:
        for l in letters:
            phase,t = rename_letter(l,dotted,theta)
            original,transformed = Counter(),Counter()
            for c,a,b in Q_letter(l):
                u,i = rename_letter(a,dotted,theta)
                v,j = rename_letter(b,dotted,theta)
                original[i,j] += c*u*v
            for c,a,b in Q_letter(t):
                transformed[a,b] += phase*c
            if original != transformed:
                raise ArithmeticError('Relabelling changes the divided-power classical differential')
            for direction in (0,1):
                raised,other = list(l),list(t)
                raised[direction] += 1
                other[dotted[direction]] += 1
                if (rename_letter(tuple(raised),dotted,theta) != (phase,tuple(other)) or
                        raised[direction] != other[dotted[direction]]):
                    raise ArithmeticError('Relabelling changes a holomorphic translation')
    return len(letters)*len(PERMUTATIONS)


def dimensions(folder,n,level):
    all_dims = defaultdict(dict)
    with gzip.open(folder/f'su{n}-cochains.csv.gz','rt') as f:
        next(f)
        for line in f:
            g,j,a,b,i,k,l,y,p,s,d,_ = map(int,line.split(','))
            if j == level:
                if g != n:
                    raise ValueError('Wrong finite-colour table')
                all_dims[a,b,i,k,l][y,p] = (s,d)
    if not all_dims:
        raise ValueError('The level is outside the registered domain')
    return all_dims


def lower_classes(base,n):
    result = {}
    with ZipFile(base) as z:
        for name in z.namelist():
            if name == 'levels.json':
                continue
            r = json.loads(z.read(name)); w = tuple(r['weight'])
            if name != f'su{n}/'+'-'.join(map(str,w))+'.json' or w in result:
                raise ValueError('Invalid lower charge archive or colour')
            result[w] = {}
            for row in r['rows']:
                words = list(map(as_word,row['words']))
                for s in row['sectors']:
                    if s['cohomology']:
                        vectors = [{} for _ in range(s['cohomology'])]
                        for i,j,c in s['class_representatives']['entries']:
                            vectors[j][words[i]] = fmpq(c)
                        result[w][row['length'],s['parity']] = vectors
    return result


def required_parents(weight, known):
    # Only two positive-degree cohomologies can contribute a proper product.
    needed = {}
    for lower in product(*(range(x+1) for x in weight)):
        upper = tuple(x-y for x,y in zip(weight,lower,strict=True))
        if not any(lower) or not any(upper):
            continue
        if lower not in known and (upper not in known or known[upper]):
            raise ValueError(('Missing a required proper-factor space',lower,upper))
        needed[lower] = known.get(lower,{})
    for i in (0,1):
        if weight[i]:
            prev = list(weight); prev[i] -= 1; prev = tuple(prev)
            if prev not in known:
                raise ValueError(('Missing translation source',prev))
            needed[prev] = known[prev]
    return needed


def counts(record):
    result = Counter(registered_blocks=2*(sum(record['weight'])+1))
    for row in record['rows']:
        for s in row['sectors']:
            result.update(cohomology=s['cohomology'], nonzero=int(s['cohomology']>0),
                          products=len(s['products_basis']), translations=len(s['translations_basis']),
                          intersection=s['intersection'],positive_quotient=s['positive_quotient'],
                          fortuitous=s['fortuitous_quotient'])
    return result


def diagonal_column(repository,base,schur,n,w):
    from cartan_dressings import run as construct
    from review_cartan_dressings import review

    record = construct(repository,base,schur,n,w)
    record['review'] = review(repository,base,schur,record)
    result = Counter(registered_blocks=record['registered_blocks'], nonzero=len(record['review']),
                     fortuitous=0, positive_quotient=0)
    for row in record['review']:
        result.update(cohomology=row['cohomology'],products=row['products'],translations=row['translations'],
                      intersection=row['products']+row['translations']-row['cohomology'])
    return record,result


def run(repository,folder,n,level,base,scratch,output,max_words=None,schur=None):
    su = native(repository)
    dims = dimensions(folder,n,level)
    known = lower_classes(base,n)
    base_hash = sha256(base.read_bytes()).hexdigest()
    representatives = sorted({dominant(w) for w in dims},key=lambda w:(max(
        dims[w][y,-1][0]+dims[w][y,1][0] for y in range(sum(w)+1)),w))
    scratch.mkdir(parents=True,exist_ok=True)
    checked,covered = [], set()
    aggregate = Counter()
    diagonals = {}
    for w in representatives:
        dy = dims[w]
        by_length = {y:[dy[y,-1],dy[y,1]] for y in range(sum(w)+1)}
        bound = max(sum(s for s,f in pair) for pair in by_length.values())
        tag = '-'.join(map(str,w))+'.json'
        if max_words is not None and bound > max_words:
            if schur is None:
                continue
            record,observed = diagonal_column(repository,base,schur,n,w)
            diagonals[tag] = record
        else:
            p = scratch/(tag+'.gz')
            if p.exists():
                record = json.loads(gzip.decompress(p.read_bytes()))
                if (record['base_sha256'],record['colours'],record['weight'],record['level']) != (base_hash,n,list(w),level):
                    raise ValueError('Checkpoint belongs to another chain or lower basis')
            else:
                lower = required_parents(w,known)
                rows,_ = solve_column(su,n,w,by_length,lower,'antisymmetrizer')
                record = dict(colours=n,level=level,weight=w,base_sha256=base_hash,rows=rows)
            audit = Counter()
            check_column(su,n,w,dy,record,required_parents(w,known),audit)
            observed = counts(record)
            if any(observed[k]!=audit[k] for k in observed if k!='registered_blocks'):
                raise ArithmeticError('The two calculations disagree')
            if not p.exists():
                temporary = p.with_suffix('.tmp')
                temporary.write_bytes(gzip.compress((json.dumps(record,separators=(',',':'))+'\n').encode(),mtime=0))
                temporary.replace(p)
        orbit = sorted({rename_weight(w,*s) for s in PERMUTATIONS})
        if any(target in covered or dims[target]!=dy for target in orbit):
            raise ArithmeticError('Charge orbit duplicates another or changes a finite/stable character')
        covered.update(orbit)
        checked.append(dict(member=tag,orbit=orbit,dimensions=observed))
        for k,v in observed.items():
            aggregate[k] += len(orbit)*v
        print(n,level,w,bound,len(covered),len(dims),flush=True)
    if max_words is not None and covered != set(dims):
        return
    if covered != set(dims):
        raise ArithmeticError('Incomplete ordinary charge inventory')
    manifest = dict(colours=n,level=level,base_sha256=base_hash,letter_checks=check_letters(level),
                    ordinary_charges=len(dims),dominant_charges=len(checked),dimensions=aggregate,representatives=checked)
    if diagonals:
        manifest['diagonal_members'] = sorted(diagonals)
        manifest['schur_sha256'] = sha256(schur.read_bytes()).hexdigest()
    if aggregate['registered_blocks']!=sum(map(len,dims.values())):
        raise ArithmeticError('Orbit block count differs from the registered domain')
    tmp=output.with_name(output.name+'.writing')
    with ZipFile(tmp,'w') as z:
        for entry in checked:
            member = entry['member']
            record = diagonals.get(member)
            if record is None:
                record = json.loads(gzip.decompress((scratch/(member+'.gz')).read_bytes()))
            save(z,member,record)
        save(z,'level.json',manifest)
    tmp.replace(output)
    print(json.dumps(aggregate),flush=True)


def expanded(repository,archive,weight):
    su=native(repository)
    with ZipFile(archive) as z:
        base=dominant(weight)
        r=json.loads(z.read('-'.join(map(str,base))+'.json'))
    dotted,theta=next(s for s in PERMUTATIONS if rename_weight(base,*s)==weight)
    for row in r.get('rows',()):
        origins=list(map(as_word,row.pop('words')))
        row['signed_words']=[rename_word(su,x,dotted,theta) for x in origins]
    if 'nonzero_sectors' in r:
        # Covectors act after the inverse permutation. Product recipes refer
        # to the supplied lower archive in the original coordinates.
        r['signed_letters'] = [rename_letter((a,b,tuple(t)),dotted,theta) for a,b,t in r['letters']]
    r['weight']=weight
    r['source_weight']=base
    r['dotted_permutation']=dotted
    r['theta_permutation']=theta
    return r


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);q=p.add_subparsers(dest='mode',required=True)
    a=q.add_parser('solve');a.add_argument('--base',type=Path,required=True);a.add_argument('--scratch',type=Path,required=True)
    a.add_argument('--level',type=int,required=True);a.add_argument('--colours',type=int,choices=(3,4),required=True)
    a.add_argument('--data',type=Path,default=Path(__file__).resolve().parent/'data');a.add_argument('--max-words',type=int)
    a.add_argument('--schur',type=Path,help='Use exact Taylor multiplicities and diagonal witnesses above --max-words')
    b=q.add_parser('expand');b.add_argument('--archive',type=Path,required=True);b.add_argument('--weight',type=int,nargs=5,required=True)
    for parser in (a,b):
        parser.add_argument('--repository',type=Path,required=True);parser.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    if args.mode=='solve':
        run(args.repository.resolve(),args.data,args.colours,args.level,args.base,args.scratch,args.out,args.max_words,args.schur)
    else:
        args.out.write_text(json.dumps(expanded(args.repository.resolve(),args.archive,tuple(args.weight)),separators=(',',':'))+'\n')
