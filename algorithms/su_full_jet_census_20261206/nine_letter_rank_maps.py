"""Specialize integral highest-weight trace images in the frozen nine-letter rank test."""
import argparse
from collections import Counter, defaultdict
import ctypes
from functools import lru_cache
import json
from math import factorial, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

from low_levels import native
from cochains import pivots
from degree_ten_census import digest, read
from nine_letter_rank_characters import dimensions
from pure_dotted_cycle import generator, profiles
from review import classical
from review_pure_dotted_cycle import backend as matching_backend
from trace_coefficients import backend as coefficient_backend, candidate


def image_basis(repository, y, shape, rank, prime, review, parity=-1):
    su=native(repository)
    a,b=shape
    shapes=list(profiles(a+b,y))
    rng=Random(17019+y+prime)
    hash_rng=Random(99007)
    width=rank+32
    projections={}
    @lru_cache(maxsize=16000)
    def derivative(word):
        return classical(word) if review else su.differential({word:1})
    images,tests,trials=[],[],[]
    for trial in range(250000):
        trace=generator(su,shapes[trial%len(shapes)],b,rng,parity)
        if not trace:
            continue
        expr=Counter()
        for w,c in trace.items():
            for dest,v in derivative(w).items():
                expr[dest]+=c*v
        expr={w:c for w,c in expr.items() if c}
        if not expr:
            continue
        test=[0]*width
        for w,c in sorted(expr.items()):
            if w not in projections:
                projections[w]=(hash_rng.randrange(width),hash_rng.randrange(1,prime))
            i,k=projections[w]
            test[i]=(test[i]+k*c)%prime
        images.append(expr)
        tests.append(test)
        trials.append(trial)
        if len(images)<rank+max(100,rank//4):
            continue
        keep=pivots(nmod_mat(tests,prime).transpose())
        if len(keep)>rank:
            raise ArithmeticError("The computed images exceed the stable chain rank")
        images=[images[k] for k in keep]
        tests=[tests[k] for k in keep]
        trials=[trials[k] for k in keep]
        if len(keep)==rank:
            print("Stable image",y,rank,"through trial",trial,flush=True)
            return images,trials
    raise ArithmeticError(("Insufficient stable generators",y,len(images)))


def groups(images):
    entries=defaultdict(dict)
    for j,expr in enumerate(images):
        for word,c in expr.items():
            content=tuple(sorted(l for tr in word for l in tr))
            entries[content].setdefault(word,{})[j]=c
    result=[]
    for content,words in sorted(entries.items()):
        items=sorted(words)
        letters=sorted(set(content))
        labels={l:i for i,l in enumerate(letters)}
        named=[tuple(tuple(labels[l] for l in tr) for tr in w) for w in items]
        types=tuple((True,content.count(l)) for l in letters)
        traces=np.asarray([[2*l+int(j+1==len(tr)) for tr in w for j,l in enumerate(tr)] for w in named],np.uint8)
        slots=np.asarray([labels[l] for l in content],np.uint8)
        rows,cols,values=[],[],[]
        for i,w in enumerate(items):
            for j,c in words[w].items():
                rows.append(i)
                cols.append(j)
                values.append(c)
        mat=csr_matrix((np.asarray(values,np.int64),(rows,cols)),shape=(len(items),len(images)))
        result.append((content,named,types,slots,traces,mat))
    return result


def finite_map(n, framed, width, prime, review, lib):
    rng=Random(43391+n*prime+len(framed))
    selected, coordinates = [], []
    evaluators,seen=[],[set() for _ in framed]
    try:
        for content,named,types,slots,traces,mat in framed:
            y=len(content)
            # Candidate vectors and integer products are reduced only after exact summation.
            terms=prod(factorial(m) for _,m in types)
            bound=terms*min(2**y,n**(y//2))
            if (terms*2**y>=2**31 or int(np.abs(mat).sum(axis=0).max())*bound>=2**63):
                raise ValueError("The integral matrix product exceeds the checked word size")
            handle=lib.pure_frame(n,y,len(named),slots,traces) if review else None
            if review and not handle:
                raise ArithmeticError("Polarized permutation frame failed")
            evaluators.append(handle)
        no_gain=0
        for turn in range(50):
            new, names=[],[]
            for z,(content,named,types,slots,traces,mat) in enumerate(framed):
                y=len(content)
                batch=[]
                for attempt in range(640):
                    m=candidate(rng.choice(named),n,types,rng)
                    if m is not None and m not in seen[z]:
                        batch.append(m)
                        seen[z].add(m)
                        if len(batch)==24:
                            break
                if not batch:
                    continue
                sites=np.asarray(batch,np.uint8)
                if review:
                    rows=np.empty((len(batch),len(named)),np.int32)
                    err=lib.pure_rows(evaluators[z],len(batch),sites,rows)
                else:
                    rows=np.empty((len(batch),len(named)),np.int64)
                    _,evaluate=coefficient_backend()
                    err=evaluate(n,y,len(named),len(batch),slots,(1<<y)-1,traces,sites,rows)
                if err:
                    raise ArithmeticError("Native trace coefficient evaluation failed")
                evaluated=(csr_matrix(rows,dtype=np.int64)@mat).toarray()%prime
                for m,row in zip(batch,evaluated,strict=True):
                    if row.any():
                        new.append(row.tolist())
                        names.append([z,m])
            pool, points=selected+new, coordinates+names
            if not pool:
                continue
            keep=pivots(nmod_mat(pool,prime).transpose())
            no_gain=no_gain+1 if len(keep)==len(selected) else 0
            selected=[pool[k] for k in keep]
            coordinates=[points[k] for k in keep]
            if len(keep)==width or no_gain==4:
                break
        if not selected:
            raise ArithmeticError("No finite image witness")
        cols=pivots(nmod_mat(selected,prime))
        det=int(nmod_mat([[row[j] for j in cols] for row in selected],prime).det())
        if not det:
            raise ArithmeticError("Singular finite image witness")
        print("Finite image",n,len(framed[0][0])-1,len(cols),det,flush=True)
        return dict(rank=len(cols),determinant=det,columns=cols,rows=coordinates)
    finally:
        for handle in evaluators:
            if handle:
                lib.pure_release(handle)


def calculate(repository,data,review):
    plan=data/"nine-letter-rank-registration.json"
    registration=read(plan)
    y=registration["length"]
    shape=tuple(registration["taylor_diagram"])
    if (y!=9 or shape!=(6,6) or registration["conjugation_parity"]!=-1
            or read(data/"su4-pure-stable.json")["stable_negative_by_length"]!=[0]*13):
        raise ValueError("The registered stable input differs")
    counts={n:[dimensions(repository,n,shape,k) for k in range(y+2)] for n in (0,3,4,5,6,7)}
    stable=[]
    previous=0
    for dimension in counts[0]:
        stable.append(dimension-previous)
        previous=stable[-1]
    prime=1000033 if review else 1000003
    results={}
    with TemporaryDirectory() as temp:
        lib=matching_backend(Path(temp)) if review else None
        for length in (y-1,y):
            images,trials=image_basis(repository,length,shape,stable[length],prime,review)
            framed=groups(images)
            record=dict(trials=trials,stable_rank=len(images),contents=[r[0] for r in framed],colours={})
            for n in (3,4,5,6,7):
                record["colours"][n]=finite_map(n,framed,len(images),prime,review,lib)
            results[length]=record
    return dict(registration_sha256=digest(plan),prime=prime,dimensions=counts,maps=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--independent",action="store_true")
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=p.parse_args()
    result=calculate(args.repository.resolve(),args.data,args.independent)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The finite colour maps differ")
