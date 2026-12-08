"""Direct forward ordered words for the native trace openings and their exact differential."""
import argparse
from collections import defaultdict
from itertools import permutations, product
import gzip
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import random
import sys

import numpy as np
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify_action import components

P = 1009
PAIRS = [(i,j) for i in range(4) for j in range(i+1,4)]


def flag_table():
    orders = [(p,(-1)**sum(x>y for i,y in enumerate(p) for x in p[:i]))
              for p in permutations(range(4))]
    triples=list(product(orders,repeat=3))
    labels=np.array([(*a[0],*b[0],*c[0],0) for a,b,c in triples],dtype=np.uint32).T
    signs=np.array([a[1]*b[1]*c[1] for a,b,c in triples],dtype=np.int64)
    return labels,signs


def source_plan(recipes,labels,signs):
    packed=[]
    def digits(slots):
        return sum(labels[j] << (2*i) for i,j in enumerate(slots))
    for (u,v),tail,spectators in recipes:
        i,j = labels[u],labels[v]
        phase=signs*np.sign(j.astype(np.int64)-i.astype(np.int64))
        key=np.minimum(i,j)*4+np.maximum(i,j)
        for slots in [tail,*spectators]:
            key=(key<<(2*len(slots))) | digits(slots)
        codes,index=np.unique(key,return_inverse=True)
        weights=np.zeros(len(codes),dtype=np.int64)
        np.add.at(weights,index,phase)
        packed.append((codes[weights!=0],weights[weights!=0]))
    codes=np.unique(np.concatenate([k for k,_ in packed]))
    col=np.concatenate([np.searchsorted(codes,k) for k,_ in packed])
    row=np.concatenate([np.full(len(k),i) for i,(k,_) in enumerate(packed)])
    matrix=csr_matrix((np.concatenate([v for _,v in packed]),(row,col)),
                      shape=(len(recipes),len(codes)))
    split=[]
    for slots in reversed([recipes[0][1],*recipes[0][2]]):
        flag=1<<(2*len(slots))
        split.append(flag+(codes & (flag-1)))
        codes=codes>>(2*len(slots))
    factors=split[:-1]
    tail=split[-1]
    # Pair and tail form one native marked functional. No trace reversal or cyclic
    # canonicalization has been used anywhere in the expansion.
    pairs=np.array([4*i+j for i,j in PAIRS],dtype=np.uint32)
    pair=np.searchsorted(pairs,codes)
    if not np.array_equal(pairs[pair],codes):
        raise ArithmeticError("Invalid literal marked slot")
    tail_flag=1<<(2*len(recipes[0][1])+1)
    opened, to_open=np.unique(pair.astype(np.uint64)*tail_flag+tail,return_inverse=True)
    opened_pair=(opened//tail_flag).astype(np.int32)
    opened_word=(opened%tail_flag).astype(np.uint32)
    closed=np.unique(np.concatenate(factors)) if factors else np.array([],dtype=np.uint32)
    return matrix,opened_pair,opened_word,to_open,closed,[np.searchsorted(closed,v) for v in factors],pair


def size(x):
    return max(-int(x.min(initial=0)),int(x.max(initial=0)))


class ForwardWords:
    def __init__(self, closed, opened):
        halves=defaultdict(set)
        def splits(words):
            parts=[]
            for length in sorted({(int(k).bit_length()-1)//2 for k in words}):
                ids=np.flatnonzero((words>=4**length)&(words<2*4**length))
                n=length//2
                left=4**n + (words[ids] & (4**n-1))
                right=words[ids] >> (2*n)
                parts.append((ids,n,length-n,left,right))
                halves[n].update(map(int,left))
                halves[length-n].update(map(int,right))
            return parts
        blocks=[splits(closed),splits(opened)]
        for n in range(max(halves),1,-1):
            halves[n-1].update(code>>2 for code in halves[n])
        self.levels={n:np.array(sorted(codes),dtype=np.uint32) for n,codes in halves.items()}
        self.steps={}
        for n,codes in self.levels.items():
            if n>=2:
                self.steps[n]=[(idx,np.searchsorted(self.levels[n-1],codes[idx]>>2))
                               for i in range(4) for idx in [np.flatnonzero((codes&3)==i)]]
        self.splits=[[(ids,n,m,np.searchsorted(self.levels[n],left),
                       np.searchsorted(self.levels[m],right)) for ids,n,m,left,right in block]
                     for block in blocks]

    def halves(self,x):
        table={0:np.eye(26)[None,:,:],1:x[self.levels[1]&3].astype(np.float64)}
        for n in range(2,max(self.levels)+1):
            value=np.empty((len(self.levels[n]),26,26),dtype=np.float64)
            for i,(ids,prev) in enumerate(self.steps[n]):
                if not len(ids):
                    continue
                parent=table[n-1][prev]
                if int(np.abs(x[i]).sum(axis=1).max())*size(parent)>=2**53:
                    raise OverflowError("Ordered half-word is outside exact binary64")
                value[ids]=x[i].astype(np.float64)@parent
            table[n]=value
        return table


def exact_dots(a,b):
    # Split the right operand into balanced digits. All partial trace sums have
    # 676 terms. A negative word entry therefore gets the same bound as a positive one.
    a=a.astype(np.int64)
    b=b.astype(np.int64)
    bound=676*size(a)
    if bound*size(b)<2**62:
        return np.einsum("nij,nji->n",a,b)
    result=np.zeros(len(a),dtype=object)
    base=2**14
    if bound*(base//2)>=2**62:
        raise OverflowError("An ordered bracket half-word is too large for the limb dot")
    shift=1
    while np.any(b):
        digit=(b+base//2)%base-base//2
        result+=shift*np.einsum("nij,nji->n",a,digit).astype(object)
        shift*=base
        b=(b-digit)//base
    return result


def exact_sum(matrix, values):
    base=2**24
    if int(abs(matrix).sum(axis=1).max())*base>=2**62:
        raise OverflowError("Literal coefficient norm is out of range")
    # Decompose nonnegative magnitudes and attach their signs to each digit.
    signs=np.sign(values).astype(np.int64)
    rest=np.abs(values)
    answer=np.zeros(matrix.shape[0],dtype=object)
    scale=1
    while np.any(rest):
        digits=np.asarray(rest%base,dtype=np.int64)*signs
        answer+=scale*(matrix@digits).astype(object)
        rest=rest//base
        scale*=base
    return answer


def sample(plan,words,x,native,need_open,do_action):
    matrix,opened_pair,opened_word,to_open,closed,factors,pair=plan
    table=words.halves(x)
    scalar=np.empty(len(closed),dtype=object)
    for ids,n,m,left,right in words.splits[0]:
        for k in range(0,len(ids),256):
            sl=slice(k,k+256)
            scalar[ids[sl]]=exact_dots(table[n][left[sl]],table[m][right[sl]])
    grams=np.ones(len(to_open),dtype=object)
    for factor in factors:
        grams*=scalar[factor]
    action=np.empty(len(opened_word),dtype=object) if do_action else None
    colours=np.empty((len(opened_word),52),dtype=np.int64) if need_open else None
    bracket=np.array([x[i]@x[j]-x[j]@x[i] for i,j in PAIRS],dtype=float)
    norm=int(np.abs(bracket).sum(axis=2).max())
    for ids,n,m,left,right in words.splits[1]:
        for k in range(0,len(ids),192):
            sl=slice(k,k+192)
            at=ids[sl]
            a,b=table[n][left[sl]],table[m][right[sl]]
            if do_action:
                if norm*size(a)>=2**53:
                    raise OverflowError("Direct bracket word exceeds exact binary64")
                action[at]=exact_dots(bracket[opened_pair[at]]@a,b)
            if need_open:
                # The bounded residues allow integral native products before the final mod.
                value=(a%P)@(b%P)
                colours[at]=(native@value.transpose(0,2,1).reshape(-1,676).T).T.astype(np.int64)%P
    deriv=exact_sum(matrix,grams*action[to_open]) if do_action else None
    result=None
    if need_open:
        result=np.zeros((matrix.shape[0],6,52),dtype=np.int64)
        coeff=np.asarray(grams%P,dtype=np.int64)
        for j in range(6):
            ids=np.flatnonzero(pair==j)
            result[:,j]=matrix[:,ids]@(coeff[ids,None]*colours[to_open[ids]]%P)%P
    return deriv,result.reshape(-1,312) if need_open else None


def run(folder, action_file, output, checkpoint):
    basis=json.loads(gzip.decompress((folder/"source-basis.json.gz").read_bytes()))
    raw=gzip.decompress((folder/"source-minor.u16.gz").read_bytes())
    if sha256(raw).hexdigest()!=basis["source_minor_sha256"]:
        raise ValueError("Saved source minor changed")
    minor=np.frombuffer(raw,dtype="<u2").reshape(999,999)
    columns=np.array(basis["columns"])
    native,_=components()
    flat=csr_matrix(native.reshape(52,676))
    by_seed={s:i for i,s in enumerate(basis["point_seeds"])}
    recipe_groups=defaultdict(list)
    for i,r in enumerate(basis["recipes"]):
        if r["width"]==0:
            _,tail,spectators=r["traces"]
            recipe_groups[len(tail),tuple(map(len,spectators))].append((i,r["traces"]))
    seeds=basis["point_seeds"]
    action=None
    if action_file:
        action=json.loads(gzip.decompress(action_file.read_bytes()))
        if "row_numerators" in action:
            if action["row_denominators"][:sum(map(len,recipe_groups.values()))] != [1]*sum(map(len,recipe_groups.values())):
                raise ArithmeticError("The published trace action has a nontrivial denominator")
            action["rows"]=action["row_numerators"]
        seeds=action["point_seeds"]
    fields={}
    for s in seeds:
        rng=random.Random(s)
        fields[s]=np.stack([sum(rng.randrange(-3,4)*v for v in native) for _ in range(4)])
    labels,signs=flag_table()
    pin=[sha256(raw).hexdigest(),sha256(action_file.read_bytes()).hexdigest() if action_file else None]
    saved=json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {"inputs":pin,"groups":0,
                                                                          "source_entries":0,"action_entries":0}
    if saved["inputs"]!=pin:
        raise ValueError("Changed inputs for direct ordered replay")
    for j,items in enumerate(recipe_groups.values()):
        if j<saved["groups"]:
            continue
        ids,recipes=zip(*items)
        plan=source_plan(recipes,labels,signs)
        words=ForwardWords(plan[4],plan[2])
        for k,s in enumerate(seeds):
            deriv,result=sample(plan,words,fields[s],flat,s in by_seed,action is not None)
            if s in by_seed:
                which=np.flatnonzero(columns//312==by_seed[s])
                if not np.array_equal(result[:,columns[which]%312],minor[np.ix_(ids,which)]):
                    raise ArithmeticError(("Independent original source coordinate mismatch",j,s))
                saved["source_entries"]+=len(which)*len(ids)
            if action is not None:
                if list(deriv)!=[action["rows"][i][k] for i in ids]:
                    raise ArithmeticError(("Independent exact trace differential mismatch",j,s))
                saved["action_entries"]+=len(ids)
        saved["groups"]=j+1
        tmp=checkpoint.with_suffix(".tmp")
        tmp.write_text(json.dumps(saved))
        tmp.replace(checkpoint)
        print(f"{j+1}/{len(recipe_groups)} ordered trace groups",flush=True)
    output.write_text(json.dumps(saved,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=HERE/"data")
    parser.add_argument("--action",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--checkpoint",type=Path,required=True)
    args=parser.parse_args()
    run(args.data,args.action,args.out,args.checkpoint)
