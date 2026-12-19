"""Independent replay of every full native F4 matter seed factor.

The producer's highest basis is shared with the scalar-transfer construction.
Check completeness independently by Weyl reflection of the entire cube
character, and all raising-power equations in tuple exterior arithmetic.
Then check all ordered-pair rows, including zeros, by inverse preimages.
This is a homogeneous coefficient packet, not an inhomogeneous decision.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import gzip
import json
from pathlib import Path
import sys
from flint import fmpz_mat, nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "f4_matter_extension_20261213"))
from ten_type_native import Native

def plus(a, b): return tuple(x+y for x,y in zip(a,b))
def minus(a,b): return tuple(x-y for x,y in zip(a,b))
def mask(word): return sum(1<<a for a in word)
def nz(row): return any(row)
def digest(p):
    h=sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):h.update(block)
    return h.hexdigest()

def main():
    assert __debug__
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--packet",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    native=Native()
    plan=json.loads((HERE/"full-scalar-character-control.json").read_text())
    spectators=json.loads((HERE.parent/"f4_matter_extension_20261213"/"review_global_plan.json").read_text())["complete_spectator_decomposition"]
    inputs=sorted(plan["inputs"],key=lambda x:x["weight"])
    assert len(inputs)==190 and len(spectators)==53
    weights=[native.labels((i,)) for i in range(52)]
    roots=[weights[i] for i in native.data["raising"]]
    cube=defaultdict(list);pair=defaultdict(list)
    for a,b,c in combinations(range(52),3):
        cube[plus(plus(weights[a],weights[b]),weights[c])].append((a,b,c))
    for a in range(52):
        for b in range(52):pair[plus(weights[a],weights[b])].append((a,b))
    assert sum(map(len,cube.values()))==22100 and sum(map(len,pair.values()))==2704
    # Independent full highest multiplicities, by Weyl alternation.
    def reflect(s, character):
        out=Counter()
        for beta,m in character.items():
            v=plus(plus(s,beta),(1,1,1,1));sign=1;steps=0
            while 0 not in v and min(v)<0:
                i=next(i for i,x in enumerate(v) if x<0)
                v=tuple(x-v[i]*r for x,r in zip(v,roots[i]))
                sign=-sign;steps+=1;assert steps<=48
            if 0 not in v:out[minus(v,(1,1,1,1))]+=sign*m
        assert all(v>=0 for v in out.values())
        return +out
    decompositions=[reflect(tuple(s["weight"]),{w:len(v) for w,v in cube.items()}) for s in spectators]
    pair_decompositions=[reflect(tuple(s["weight"]),{w:len(v) for w,v in pair.items()}) for s in spectators]
    all_matter_types=set().union(*(set(x) for x in pair_decompositions))
    terminal_types={tuple(i["weight"]) for i in inputs}
    # Matter source types outside terminal scalar space have zero left map.
    # Their actual old RHS must still be checked, not inferred from this packet.
    outside=sorted(all_matter_types-terminal_types)
    inverse=defaultdict(list)
    for a,b in combinations(range(52),2):
        for mark,v in native.brackets[a][b].items():
            inverse[mark].append((a,b,v))
    @lru_cache(maxsize=150000)
    def power(word,root,n):
        r=Counter({word:1})
        for _ in range(n):
            z=Counter()
            for w,v in r.items():
                for u,c in native.action(root,w):z[u]+=v*c
            r=Counter({w:v for w,v in z.items() if v})
            if not r:break
        return tuple(r.items())
    counts=Counter();records=[]
    with gzip.open(args.packet,"rt") as f:
        assert f.readline().split()==["F4_MATTER_SEEDS_V1","190"]
        for item in inputs:
            lam=tuple(item["weight"]);width,ns,ng=item["raw"],item["final"],item["ghost"]
            h=f.readline().split();assert h==["I",*map(str,lam),str(width),str(ns),str(ng)]
            if not ng:continue
            before=counts.copy();offset=0
            for t,s in enumerate(spectators):
                sw=tuple(s["weight"]);copies=s["copies"];delta=minus(lam,sw)
                words=cube.get(delta,[]);keys=pair.get(delta,[])
                d=decompositions[t].get(lam,0)
                assert f.readline().split()==["S",str(t),str(copies),str(offset),str(d),str(len(words)),str(len(keys))]
                offset+=copies*d;K={}
                for w in words:
                    line=f.readline().split()
                    assert line[:2]==["C",str(mask(w))] and len(line)==2+d
                    K[w]=list(map(int,line[2:]))
                if d:
                    a=list(K.values())
                    r=nmod_mat([[v%1000003 for v in row] for row in a],1000003).rank()
                    if r!=d:r=fmpz_mat(a).rank()
                    assert r==d,(lam,sw,r,d)
                    for simple,root in enumerate(native.data["raising"]):
                        residual={}
                        for w,row in K.items():
                            if not nz(row):continue
                            for changed,coef in power(w,root,sw[simple]+1):
                                q=residual.setdefault(changed,[0]*d)
                                for j,v in enumerate(row):q[j]+=coef*v
                        assert all(not nz(row) for row in residual.values()),(lam,sw,simple)
                        counts["presentation_rows"]+=len(residual)
                        counts["presentation_positions"]+=len(residual)*d
                counts["seed_positions"]+=len(words)*d
                # Inverse preimage enumeration from each original output row.
                # The sign is computed from positions in the sorted input tuple,
                # independently of the producer's forward bit-mask routine.
                for a,b in keys:
                    actual=[0]*d
                    for i,j,v in inverse[a]:
                        if b==i or b==j:continue
                        w=tuple(sorted((i,j,b)))
                        assert w in K
                        sign=(-1)**(w.index(i)+w.index(j)-1)
                        for k,x in enumerate(K[w]):actual[k]+=v*sign*x
                    line=f.readline().split()
                    assert line[:3]==["R",str(a),str(b)] and len(line)==3+d
                    assert actual==list(map(int,line[3:])),(lam,sw,a,b)
                    counts["pair_rows"]+=1
                    counts["factor_positions"]+=d
                    counts["nonzero_factor_positions"]+=sum(x!=0 for x in actual)
                    counts["raw_paired_positions"]+=copies*ng*d
                counts["blocks"]+=1
            assert offset==width
            counts["raw_columns"]+=width;counts["raw_paired_columns"]+=width*ng
            counts["final_paired_columns"]+=ns*ng
            records.append({"weight":lam,"raw":width,"scalar":ns,"ghost":ng,
                            "counts":dict(counts-before)})
        assert not f.read().strip()
    assert len(records)==97 and counts["blocks"]==97*53
    assert counts["raw_columns"]==126002 and counts["raw_paired_columns"]==294994
    assert counts["final_paired_columns"]==30112
    receipt={"passed":True,"scope":"Complete factored homogeneous matter restriction in the original raw highest cube coordinates; old RHS and augmented solve not checked",
             "counts":dict(counts),"active_types":len(records),"complete_matter_source_types":len(all_matter_types),
             "matter_source_types_outside_terminal_scalar":outside,
             "packet_sha256":digest(args.packet),"native_sha256":native.native_sha256,"records":records,
             "score_credit":0}
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k!="records"}),flush=True)
if __name__=="__main__":main()
