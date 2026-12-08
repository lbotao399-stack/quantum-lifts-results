"""Independent native replay of the complete 315 by 67 scalar differential."""
import argparse
from collections import Counter
from functools import cache
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from math import factorial, gcd, prod
from pathlib import Path
import random

import numpy as np
from scipy.sparse import csr_matrix

from verify_native import determinant, sign

HERE = Path(__file__).resolve().parent
P = 1009
SHAPE = (4,3,3,1)
PAIRS = [(i,j) for i in range(4) for j in range(i+1,4)]
LIMIT = 2**62


def load(name):
    return json.loads(gzip.decompress((HERE/"data"/name).read_bytes()))


def components():
    inputs = HERE.parent/"f4_native_checkpoint_20261204/albert_bank"
    raw = (HERE.parent/"f4_resume_20261204/native26.json.gz").read_bytes()
    cubic_data = (inputs/"cubic.json").read_bytes()
    if (sha256(raw).hexdigest() != "49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0"
        or sha256(cubic_data).hexdigest() != "03ad3705cc69c129c53b4c6b2e43891e910b2c619a7f6a9bf24070b821937221"):
        raise ValueError("Native inputs changed")
    native = json.loads(gzip.decompress(raw))
    generators = np.zeros((52,26,26),dtype=np.int64)
    h = np.zeros((26,26),dtype=np.int64)
    for i,j,v in native["form"]:
        h[i,j] = int(v)
    for n,entries in enumerate(native["matrices"]):
        for i,j,v in entries:
            generators[n,i,j] = int(v)
    d = np.zeros_like(h)
    for i,j,num,den in json.loads((inputs/"input-verification.json").read_bytes())["inverse_metric"]:
        value = 3*Fraction(num,den)
        if value.denominator!=1:
            raise ArithmeticError("Nonintegral scaled inverse")
        d[i,j] = int(value)
    if not np.array_equal(h@d,3*np.eye(26)) or np.any(generators.swapaxes(1,2)@h+h@generators):
        raise ArithmeticError("Metric identities failed")
    cubic = np.zeros((26,)*3,dtype=np.int64)
    for i,j,k,v in json.loads(cubic_data)["cubic"]:
        cubic[i,j,k] = v
    high = np.einsum("ia,abc->ibc",d,cubic)
    high = np.einsum("jb,ibc->ijc",d,high)
    high = np.einsum("kc,ijc->ijk",d,high)
    def connect(t,m):
        return (t.reshape(676,26) @ m @ t.reshape(26,676)).reshape((26,)*4)
    high_corner = connect(high,h)
    if np.any(high_corner%27):
        raise ArithmeticError("Invalid four-cubic numerator")
    return generators,{3:(cubic,high,27),4:(connect(cubic,d),high_corner//27,81)}


FLAGS = [(tuple(chain for col in flags for chain in col),prod(sign(c) for c in flags))
         for flags in product(*(permutations(range(n)) for n in SHAPE))]


def trace_plan(recipes):
    universe, rows = {},[]
    for recipe in recipes:
        marked_word,*spectators = recipe
        (u,v),*tail = marked_word
        row=Counter()
        for labels,phase in FLAGS:
            i,j=labels[u],labels[v]
            if i==j:
                continue
            pair=PAIRS.index((min(i,j),max(i,j)))
            w=tuple(labels[t[0]] for t in tail)
            # All ordered spectator words are kept; no trace reflection or bracket expansion.
            factors=tuple(tuple(labels[t[0]] for t in word) for word in spectators)
            pos=universe.setdefault((pair,w,factors),len(universe))
            row[pos]+=phase if i<j else -phase
        rows.append({i:c for i,c in row.items() if c})
    rr,cc,v=[],[],[]
    for i,r in enumerate(rows):
        for j,co in r.items():
            rr.append(i); cc.append(j); v.append(co)
    matrix=csr_matrix((v,(rr,cc)),shape=(len(rows),len(universe)),dtype=np.int64)
    return list(universe),matrix,rows


def mag(a):
    return max(abs(int(a.min())),abs(int(a.max())))


def trace_sample(plan,x,brackets,native,open_colour):
    entries,linear,rows=plan
    @cache
    def part(w):
        if len(w)==1:
            return x[w[0]]
        rest=part(w[1:])
        if 26*mag(rest)*mag(x[w[0]])>=LIMIT:
            raise OverflowError("Integer word bound")
        return x[w[0]]@rest
    @cache
    def full(w):
        if len(w)==1:
            return x[w[0]]
        cut=(len(w)+1)//2
        a,b=part(w[:cut]),part(w[cut:])
        if 26*mag(a)*mag(b)>=LIMIT:
            raise OverflowError("Joined word bound")
        return a@b
    @cache
    def factor(w):
        return int(np.trace(full(w)))
    @cache
    def y_trace(pair,w):
        a,b=brackets[pair],full(w)
        if 676*mag(a)*mag(b)<LIMIT:
            return int(np.einsum("ij,ji->",a,b))
        return sum(int(i)*int(j) for i,j in zip(a.ravel(),b.T.ravel()))
    @cache
    def opened(w):
        return (native @ (full(w).T.ravel()%P)) % P
    factors=[prod(factor(w) for w in others) for _,_,others in entries]
    vals=[g*y_trace(pair,w) for (pair,w,_),g in zip(entries,factors)]
    action=[sum(c*vals[j] for j,c in r.items()) for r in rows]
    source=None
    if open_colour:
        source=np.zeros((linear.shape[0],6,52),dtype=np.int64)
        for pair in range(6):
            indices=[i for i,v in enumerate(entries) if v[0]==pair]
            if indices:
                block=np.stack([(factors[i]%P)*opened(entries[i][1]) for i in indices])
                source[:,pair] = linear[:,indices] @ block % P
        source=source.reshape(len(rows),312)
    for fn in (opened,y_trace,factor,full,part):
        fn.cache_clear()
    return action,source


@cache
def marked_assignments(first_col,second_col):
    grouped=Counter()
    for flags in product(*(permutations(range(n)) for n in SHAPE)):
        cols=list(flags)
        i=cols[first_col][0]; cols[first_col]=cols[first_col][1:]
        j=cols[second_col][0]; cols[second_col]=cols[second_col][1:]
        if i==j or (first_col==second_col and i>j):
            continue
        pair=PAIRS.index((min(i,j),max(i,j)))
        factor=(1 if i<j else -1)*prod(sign(col) for col in flags)*prod(sign(col) for col in cols)
        grouped[pair,tuple(tuple(sorted(col)) for col in cols),factor]+=1
    for (_,remaining,_),n in grouped.items():
        if n!=prod(factorial(len(col)) for col in remaining):
            raise ArithmeticError("Incomplete column permutation group")
    return list(grouped)


def apply_column(value,matrices,norms,arms,labels):
    if not arms:
        return value
    answer=np.zeros_like(value)
    total_bound=0
    def visit(node,used,remaining):
        nonlocal total_bound
        if not remaining:
            total_bound += mag(node)
            if total_bound>=LIMIT:
                raise ArithmeticError("Independent alternating sum bound exceeded")
            np.add(answer,sign(used)*node,out=answer)
            return
        arm=arms[len(used)]
        front=np.moveaxis(node,arm,0)
        bound=mag(front)
        for i in remaining:
            if norms[i]*bound>=LIMIT:
                raise ArithmeticError("Independent sparse action bound exceeded")
            nxt=(matrices[i]@front.reshape(26,-1)).reshape(front.shape)
            visit(np.moveaxis(nxt,0,arm),used+(i,),tuple(j for j in remaining if j!=i))
    visit(value,(),tuple(labels))
    return answer


def prepare_graphs(recipes,bases):
    groups={}
    for i,spec in enumerate(recipes):
        width=spec["width"]
        arms=tuple(tuple(a) for a in spec["axes"])
        key=(width,tuple(spec["marked_columns"]),tuple(spec["order"]),arms)
        arm=spec["marked_arm"]
        low=bases[width][0].transpose(spec["lower_axes"])
        sparse=csr_matrix(np.moveaxis(low,arm,0).reshape(26,-1))
        norm=int(abs(sparse).sum(axis=1).max())
        groups.setdefault(key,[]).append((i,arm,sparse,norm))
    return groups


def graph_sample(groups,bases,x,brackets,native,open_colour,n):
    matrices=[csr_matrix(t) for t in x]
    norms=[int(abs(m).sum(axis=1).max()) for m in matrices]
    action=[0]*n
    source=np.zeros((n,6,52),dtype=np.int64) if open_colour else None
    for (width,marks,order,axes),recipes in groups.items():
        for pair,remaining,phase in marked_assignments(*marks):
            value=bases[width][1]
            for col,arms in zip(order,axes):
                value=apply_column(value,matrices,norms,arms,remaining[col])
            by_arm={}
            for i,arm,low,norm in recipes:
                if arm not in by_arm:
                    front=np.moveaxis(value,arm,0).reshape(26,-1)
                    by_arm[arm]=front,mag(front)
                front,bound=by_arm[arm]
                if norm*bound>=LIMIT:
                    raise ArithmeticError("Native graph colour contraction bound exceeded")
                dual=low@front.T
                m=brackets[pair]
                if 676*mag(dual)*mag(m)<LIMIT:
                    inner=int(np.sum(dual*m))
                else:
                    inner=sum(int(a)*int(b) for a,b in zip(dual.ravel(),m.ravel()))
                action[i]+=phase*inner
                if open_colour:
                    source[i,pair]+=phase*(native@(dual.ravel()%P))
    if open_colour:
        source=source.reshape(n,312)%P
    return action,source


def run(receipt,checkpoint):
    b=load("source-basis.json.gz")
    a=load("action.json.gz")
    raw=gzip.decompress((HERE/"data/source-minor.u16.gz").read_bytes())
    if sha256(raw).hexdigest()!=b["minor_raw_sha256"]:
        raise ValueError("Corrupt native source minor")
    wanted=np.frombuffer(raw,dtype="<u2").reshape(315,315)
    native,bases=components()
    native_flat=csr_matrix(native.reshape(52,676))
    traces=[r["traces"] for r in b["recipes"] if r["width"]==0]
    graphs=[r for r in b["recipes"] if r["width"]]
    if len(traces)!=298 or [r["width"] for r in b["recipes"]]!=[0]*298+[3]*12+[4]*5:
        raise ArithmeticError("Unexpected source inventory")
    plan=trace_plan(traces)
    groups=prepare_graphs(graphs,bases)
    if a["row_denominators"]!=[1]*298+[27]*12+[81]*5:
        raise ArithmeticError("Native denominators changed")
    frame={s:k for k,s in enumerate(b["seeds"])}
    saved={"next":0,"checked_minor_entries":0}
    for j,seed in enumerate(a["point_seeds"]):
        rng=random.Random(seed)
        coeff=[[rng.randrange(-3,4) for _ in range(52)] for _ in range(4)]
        x=np.stack([sum(k*m for k,m in zip(row,native)) for row in coeff])
        brackets=[x[i]@x[k]-x[k]@x[i] for i,k in PAIRS]
        columns=[(k,col%312) for k,col in enumerate(b["selected_columns"])
                 if seed in frame and col//312==frame[seed]]
        tv,ts=trace_sample(plan,x,brackets,native_flat,bool(columns))
        gv,gs=graph_sample(groups,bases,x,brackets,native_flat,bool(columns),len(graphs))
        if tv+gv != [r[j] for r in a["row_numerators"]]:
            bad=[i for i,v in enumerate(tv+gv) if a["row_numerators"][i][j]!=v]
            raise ArithmeticError(("Independent rational action",seed,bad))
        if columns:
            joint=np.vstack((ts,gs))
            denom_inv=np.array([pow(v,-1,P) for v in a["row_denominators"]])
            joint=joint*denom_inv[:,None]%P
            if not np.array_equal(joint[:,[col for _,col in columns]],wanted[:,[k for k,_ in columns]]):
                raise ArithmeticError(("Independent source minor",seed))
            saved["checked_minor_entries"]+=315*len(columns)
        saved["next"]=j+1
        if checkpoint:
            tmp=checkpoint.with_suffix(".tmp")
            tmp.write_text(json.dumps(saved)); tmp.replace(checkpoint)
        if (j+1)%5==0:
            print(f"{j+1}/67 full native action columns",flush=True)
    source_det=determinant(wanted.tolist(),P)
    ell=a["primitive_evaluation_covector"]
    rows=a["row_numerators"]
    if (saved["checked_minor_entries"]!=315**2 or source_det!=b["determinant"] or not source_det
        or len(ell)!=67 or gcd(*ell)!=1 or any(sum(v*c for v,c in zip(r,ell)) for r in rows)):
        raise ArithmeticError("Characteristic-zero upper rank certificate failed")
    pivot=a["independent_source_rows"]
    # A nonzero (66,66) coordinate minor supplies the matching lower bound.
    from flint import nmod_mat
    sub=np.array([[v*pow(a["row_denominators"][i],-1,P)%P for v in rows[i]] for i in pivot])
    reduced=nmod_mat(sub.tolist(),P).rref()[0].tolist()
    cols=[next(i for i,v in enumerate(r) if v) for r in reduced if any(r)]
    low_det=determinant(sub[:,cols].tolist(),P)
    scalar=json.loads((HERE/"actual-scalar.json").read_bytes())["4331"]
    actual=sum(c*scalar["row"][i] for c,i in zip(ell,scalar["selected_points"]))%P
    if len(cols)!=66 or not low_det or not actual:
        raise ArithmeticError("Image minor or scalar witness vanished")
    result={"source_minor_entries":315**2,"source_determinant_mod_1009":source_det,
            "exact_action_entries":315*67,"image_minor_columns":cols,
            "image_determinant_mod_1009":low_det,"exact_covector_zero_residuals":315,
            "actual_scalar_pairing_mod_1009":actual,"rational_rank":66,
            "homogeneous_predecessors":249,"scalar_cohomology_dimension":1}
    if receipt:
        receipt.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path)
    parser.add_argument("--progress",type=Path,
                        help="Write progress after each column. Every invocation replays the complete matrix.")
    args=parser.parse_args()
    run(args.receipt,args.progress)
