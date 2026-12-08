"""Exact signed-column trace expansions and batched native evaluations at degree thirteen."""
import argparse
from functools import cache
from itertools import permutations, product
import json
from math import prod
from pathlib import Path
import random
import sys

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from characters import partitions
from trace_boundaries import assignment, generators, independent, parity

HEIGHTS=(4,4,4,1)
P=1009


@cache
def flags(heights):
    tuples=list(product(*(permutations(range(n)) for n in heights)))
    labels=np.array([sum(t,()) for t in tuples],dtype=np.uint32).T.copy()
    signs=np.array([prod(parity(p) for p in t) for t in tuples],dtype=np.int32)
    return labels,signs


def raw_code(word,labels):
    value=np.zeros(labels.shape[1],dtype=np.uint32)
    for j in word:
        value=(value<<2)|labels[j]
    return value


def cyclic(code,length):
    best=code
    mask=(1<<(2*length))-1
    for _ in range(1,length):
        code=((code<<2)&mask)|(code>>(2*(length-1)))
        best=np.minimum(best,code)
    return best


def trace_product(word_list, labels, signs, key):
    codes=[]
    for word in word_list:
        direct=cyclic(raw_code(word,labels),len(word))
        reversed_word=cyclic(raw_code(word[::-1],labels),len(word))
        if len(word)%2:
            signs*=np.sign(reversed_word.astype(np.int64)-direct.astype(np.int64)).astype(np.int32)
        codes.append(np.minimum(direct,reversed_word))
    lengths=[len(w) for w in word_list]
    for length in sorted(set(lengths)):
        block=np.stack([code for n,code in zip(lengths,codes) if n==length])
        block.sort(axis=0)
        for code in block:
            key=(key<<(2*length))|code
    distinct,idx=np.unique(key,return_inverse=True)
    sums=np.zeros(len(distinct),dtype=np.int32)
    np.add.at(sums,idx,signs)
    good=sums!=0
    return distinct[good],sums[good]


def expand(recipe,labels,epsilon):
    return trace_product(recipe, labels, epsilon.copy(), np.zeros(len(epsilon), dtype=np.uint32))


def bank(per_case):
    rng=random.Random(20261205174)
    labels,signs=flags(HEIGHTS)
    result=[]
    for lengths in partitions(13,2):
        recipes=[]
        expanded=[]
        for _ in range(per_case):
            slots=list(range(13)); rng.shuffle(slots)
            traces=[];pos=0
            for n in lengths:
                traces.append(tuple(slots[pos:pos+n]));pos+=n
            recipes.append(traces)
            expanded.append(expand(traces,labels,signs))
        all_keys=np.unique(np.concatenate([key for key,_ in expanded]))
        rr=[];cc=[];vv=[]
        for j,(key,v) in enumerate(expanded):
            if len(key):
                rr.append(np.full(len(key),j));cc.append(np.searchsorted(all_keys,key));vv.append(v)
        if not rr:
            continue
        mat=csr_matrix((np.concatenate(vv).astype(np.int64),
                       (np.concatenate(rr),np.concatenate(cc))),shape=(len(recipes),len(all_keys)))
        rest=all_keys.copy()
        codes=[]
        for n in reversed(lengths):
            codes.append((n,((1<<(2*n))+(rest&((1<<(2*n))-1))).astype(np.uint32)))
            rest>>=2*n
        if np.any(rest):
            raise ArithmeticError("Corrupt concatenated trace record")
        result.append((recipes,mat,codes))
    return result


class Words:
    def __init__(self,words):
        self.words=np.unique(words)
        halves={1:set()}
        self.split=[]
        for length in sorted({(int(code).bit_length()-1)//2 for code in self.words}):
            index=np.flatnonzero((self.words>=1<<(2*length))&(self.words<1<<(2*length+1)))
            if length == 1:
                self.single = index
                continue
            codes=self.words[index]
            suffix_length=length//2
            prefix=codes>>(2*suffix_length)
            suffix=(1<<(2*suffix_length))+(codes&((1<<(2*suffix_length))-1))
            self.split.append((index,length-suffix_length,suffix_length,prefix,suffix))
            for n,array in ((length-suffix_length,prefix),(suffix_length,suffix)):
                halves.setdefault(n,set()).update(map(int,array))
        for n in range(max(halves),1,-1):
            halves.setdefault(n-1,set()).update(c>>2 for c in halves[n])
        self.halves={n:np.array(sorted(items),dtype=np.uint32) for n,items in halves.items()}
        self.steps={}
        for n,codes in self.halves.items():
            if n>1:
                self.steps[n]=[(np.flatnonzero((codes&3)==i),
                                np.searchsorted(self.halves[n-1],codes[(codes&3)==i]>>2))
                               for i in range(4)]
        self.split=[(idx,n,m,np.searchsorted(self.halves[n],left),
                     np.searchsorted(self.halves[m],right)) for idx,n,m,left,right in self.split]

    def half_matrices(self,x):
        # All BLAS operands are integral residues. The longest unreduced dot has 676 terms.
        if 676*(P-1)**2>=2**53:
            raise ArithmeticError("Trace dot products exceed the exact binary64 range")
        table={1:x[self.halves[1]&3]}
        for n in range(2,max(self.halves)+1):
            values=np.empty((len(self.halves[n]),26,26),dtype=np.float64)
            for i,(index,parents) in enumerate(self.steps[n]):
                block=(table[n-1][parents].reshape(-1,26)@x[i]).reshape(-1,26,26)
                values[index]=block-P*np.floor(block/P)
            table[n]=values
        return table

    def evaluate(self,x):
        table = self.half_matrices(x)
        trace=np.zeros(len(self.words),dtype=np.int64)
        if hasattr(self,'single'):
            trace[self.single] = x[self.words[self.single]&3].trace(axis1=1,axis2=2).astype(np.int64)%P
        for ids,n,m,li,ri in self.split:
            for at in range(0,len(ids),128):
                take=slice(at,at+128)
                value=np.einsum("kij,kji->k",table[n][li[take]],table[m][ri[take]])
                trace[ids[take]]=value.astype(np.int64)%P
        return trace

    def open_colours(self, x, generators):
        """Coefficient of each native colour in the distinguished marked trace."""
        table = self.half_matrices(x)
        values = np.empty((len(self.words), 52), dtype=np.int64)

        def contract(matrices):
            dual = matrices.transpose(0, 2, 1).reshape(-1, 676)
            return (generators @ dual.T).T.astype(np.int64) % P

        if hasattr(self, 'single'):
            values[self.single] = contract(x[self.words[self.single] & 3])
        for ids, n, m, left, right in self.split:
            for start in range(0, len(ids), 128):
                batch = slice(start, start+128)
                matrices = table[n][left[batch]] @ table[m][right[batch]]
                values[ids[batch]] = contract(matrices - P*np.floor(matrices/P))
        return values


def run(per_case,points,out):
    groups=bank(per_case)
    words=Words(np.concatenate([w for _,_,parts in groups for _,w in parts]))
    plans=[(mat,[np.searchsorted(words.words,w) for _,w in parts]) for _,mat,parts in groups]
    seeds=list(range(20261205000,20261205000+points))
    matrices=generators()
    arrays=[]
    print(f"{len(words.words)} cyclic trace words at {len(seeds)} points",flush=True)
    for j,seed in enumerate(seeds):
        trace=words.evaluate((assignment(seed,matrices)%P).astype(np.float64))
        values=[]
        for mat,parts in plans:
            monomial=np.ones(mat.shape[1],dtype=np.int64)
            for idx in parts:
                monomial=monomial*trace[idx]%P
            values.extend((mat@monomial%P).tolist())
        arrays.append(values)
        if (j+1)%30==0:
            print(f"{j+1}/{points} points",flush=True)
    data=np.array(arrays).T
    chosen=independent(data,P)
    selected=data[chosen]
    cols=independent(selected.T,P)
    all_recipes=[r for recipes,_,_ in groups for r in recipes]
    result={"ordinary_shape":[4,3,3,3],"column_heights":HEIGHTS,"prime":P,"per_case":per_case,
            "candidate_count":len(all_recipes),"point_seeds":seeds,"selected_recipe_ids":chosen,
            "recipes":[all_recipes[i] for i in chosen],"rows":selected.tolist(),
            "rank_lower_bound":len(chosen),"selected_points":cols,
            "minor_determinant":int(nmod_mat(selected[:,cols].tolist(),P).det())}
    out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({k:result[k] for k in ("candidate_count","rank_lower_bound","minor_determinant")})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--per-case",type=int,default=96)
    parser.add_argument("--points",type=int,default=180)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args();run(args.per_case,args.points,args.out)
