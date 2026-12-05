"""Independent signed-permutation and adjoint-colour replay of all rational Albert image coordinates."""
import argparse
from collections import defaultdict
from functools import cache, lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import random

import numpy as np
from scipy.sparse import csr_matrix
from flint import fmpq_mat

from incoming_matrix import FAMILIES, HERE, source
from albert_scalar import historical_corners
from cubic_boundaries import CUBIC
from literal_graphs import flags_with_holes
from review_integer_traces import component_rules
from trace_boundaries import NATIVE
from verify import ADJOINT
from verify_native import sign


def maxabs(x):
    return max(abs(int(x.max(initial=0))), abs(int(x.min(initial=0))))


@cache
def tensors():
    g = json.loads(gzip.decompress(NATIVE.read_bytes()))
    native = np.zeros((52,26,26),dtype=np.int64)
    for i, entries in enumerate(g["matrices"]):
        for j,k,v in entries:
            native[i,j,k] = v
    h = np.zeros((26,26),dtype=np.int64)
    for i,j,v in g["form"]:
        h[i,j] = v
    inv = 3*fmpq_mat(h.tolist()).inv()
    if any(v.denominator!=1 for v in inv.entries()):
        raise ArithmeticError("Independent native metric denominator failed")
    d = np.asarray(inv.tolist(),dtype=np.int64)
    lower = np.zeros((26,26,26),dtype=np.int64)
    for i,j,k,v in json.loads(CUBIC.read_bytes())["cubic"]:
        lower[i,j,k] = v
    upper = np.einsum("ijk,pi,qj,rk->pqr",lower,d,d,d,optimize=True)
    low4, high4 = historical_corners()
    adj = np.zeros((52,52,52),dtype=np.int64)
    for i, entries in enumerate(json.loads(gzip.decompress(ADJOINT.read_bytes()))["scientific"]["matrices"]):
        for j,k,num,den in entries:
            if den!=1:
                raise ArithmeticError("Nonintegral adjoint structure constant")
            adj[i,j,k]=num
    return native, adj, {3:(lower,upper,27),4:(low4,high4.transpose(0,2,1,3),81)}


@cache
def point(seed):
    native, adj, _ = tensors()
    rng = random.Random(seed)
    coords = np.zeros((4,52),dtype=np.int64)
    for row in coords:
        for i in rng.sample(range(52),8):
            row[i] = rng.choice((-1,1))
    x = (coords@native.reshape(52,676)).reshape(4,26,26)
    ops = (coords@adj.reshape(52,-1)).reshape(4,52,52)
    for v,op in zip(x,ops):
        if not np.array_equal(op.T@native.reshape(52,676),(v@native-native@v).reshape(52,676)):
            raise ArithmeticError("The two colour realizations disagree")
    return x,ops,coords


def act_tensor(t, op, axis):
    op = csr_matrix(op)
    if int(abs(op).sum(axis=1).max())*maxabs(t) >= 2**62:
        raise OverflowError("Integer arm exceeds replay bound")
    v = np.moveaxis(t,axis,0)
    return np.moveaxis((op@v.reshape(26,-1)).reshape(v.shape),0,axis)


def ordered_columns(t, pattern, fields, labels):
    for col, axes in pattern:
        if not axes:
            continue
        selected=labels[col]
        if len(axes)!=len(selected):
            raise ArithmeticError("Wrong number of alternating colour slots")
        # For each ordered prefix reconstruct its tensor, then add all full permutations.
        ans=np.zeros_like(t)
        def visit(prev,order,remaining):
            if not remaining:
                if maxabs(ans)+maxabs(prev)>=2**62:
                    raise OverflowError("Signed integer corner exceeds replay bound")
                ans[:] += sign(order)*prev
                return
            axis=axes[len(order)]
            for i in remaining:
                visit(act_tensor(prev,fields[i],axis),order+(i,),tuple(k for k in remaining if k!=i))
        visit(t,(),selected)
        t=ans
    return t


def dot(a,b):
    l,r=a.ravel(),b.ravel()
    size=maxabs(l)*maxabs(r)
    if size==0: return 0
    if size>=2**56: return sum(int(i)*int(j) for i,j in zip(l,r))
    step=max(1,(2**56-1)//size)
    return sum(int(l[i:i+step]@r[i:i+step]) for i in range(0,len(l),step))


def open_colour(left,right,arm,native):
    l=np.moveaxis(left,arm,0).reshape(26,-1)
    r=np.moveaxis(right,arm,0).reshape(26,-1)
    bound=maxabs(l)*maxabs(r)
    if not bound: return np.zeros(52,dtype=np.int64)
    if bound>=2**52:
        return np.array([dot(left,act_tensor(right,t,arm)) for t in native],dtype=object)
    step=max(1,(2**52-1)//bound)
    result=np.zeros((26,26),dtype=object)
    for pos in range(0,l.shape[1],step):
        # The right network is transported through the inverse joining permutation.
        vals=r[:,pos:pos+step].astype(float)@l[:,pos:pos+step].T.astype(float)
        result+=vals.astype(np.int64).T
    return native.reshape(52,676).astype(object)@result.ravel()


def forward_graphs(recs, heights, x, ops, coords, rules, third, parity):
    native,_,base=tensors()
    rec=recs[0];low,high,den=base[rec["width"]]
    fmt=rec.get("spectator","") if third else rec.get("product","")
    slots=tuple(rec.get("slots",()))
    fixed_flags=flags_with_holes(heights,slots)
    sides=(tuple(csr_matrix(v.T) for v in x),tuple(csr_matrix(v) for v in x))
    @lru_cache(maxsize=28)
    def piece(side,used):
        which=("left","right")[side]
        return ordered_columns((low,high)[side],rec[which],sides[side],dict(used))
    combined=defaultdict(lambda:np.zeros((52,52) if third else 52,dtype=np.int64))
    for key,c in rules.items():
        labels,mark=key[:-1],key[-1]
        combined[labels]+=c*(ops[mark[0]] if third else ops[mark[0]]@coords[mark[1]])
    ans=np.zeros((len(recs),52),dtype=object)
    for labels,op in combined.items():
        fixed_matrix=None if third else (op@native.reshape(52,676)).reshape(26,26)
        for raw_fixed,rest,phase in fixed_flags:
            fixed=[x[labels[col][j]] for col,j in zip(slots,raw_fixed)]
            subs=[tuple(col[j] for j in part) for col,part in zip(labels,rest)]
            l,r=(piece(i,tuple((c,subs[c]) for c in sorted({c for c,ax in rec[side] if ax})))
                 for i,side in enumerate(("left","right")))
            for j,row in enumerate(recs):
                join=tuple(row["join"]);right=r.transpose(np.argsort(join))
                def word(ordered):
                    pos=next(k for k,(arm,t) in enumerate(ordered) if t is None)
                    before,after=l,right
                    for arm,mat in ordered[:pos]: before=act_tensor(before,mat.T,join[arm])
                    for arm,mat in reversed(ordered[pos+1:]): after=act_tensor(after,mat,join[arm])
                    return open_colour(before,after,join[ordered[pos][0]],native)
                if third:
                    val=word([(row["arm"],None)])@op.astype(object)
                    if fmt=="gram": val*=dot(fixed[0].T,fixed[1])
                elif fmt=="test":
                    stem=dot(l,act_tensor(right,fixed_matrix,join[row["arm"]]))
                    test=native.reshape(52,676)@fixed[0].T.ravel()
                    val=word([(row["arm"],None)])*dot(fixed_matrix.T,fixed[0])+parity*stem*test.astype(object)
                elif fmt in ("pair","pair1","pair2"):
                    eye=np.eye(26,dtype=np.int64)
                    a=fixed[0] if fixed else eye;b=fixed[1] if len(fixed)>1 else eye
                    # insert each original colour direction in the two literal trace positions
                    fixed_a=fixed_matrix@a; fixed_b=fixed_matrix@b
                    val=dot(l,right)*np.asarray([dot(fixed_a.T,t@b)+parity*dot((t@a).T,fixed_b) for t in native],dtype=object)
                elif fmt in ("","bridge","gram"):
                    a,b=row["marked_arms"]; between=[(rec["bridge_arm"],fixed[0])] if fmt=="bridge" else []
                    val=word([(a,fixed_matrix),*between,(b,None)])+parity*word([(a,None),*between,(b,fixed_matrix)])
                    if fmt=="gram":val*=dot(fixed[0].T,fixed[1])
                else:
                    raise ValueError(("Unreviewed graph type",fmt))
                ans[j]+=phase*val
    piece.cache_clear()
    return (81//den)*ans


def run(name,archive,detector,checkpoint,component=0):
    b=json.loads(gzip.decompress(source(name,HERE/"data").read_bytes()))
    third=name.startswith("third-"); rule=component_rules(b,third,component)
    cols=np.array(json.loads(gzip.decompress(detector.read_bytes()))["point_colour_columns"])
    raw=gzip.decompress(archive.read_bytes());ref=np.frombuffer(raw,dtype="<i8").reshape(-1,len(cols))
    digest=sha256(raw).hexdigest();del raw
    by_group=defaultdict(list)
    for i,r in enumerate(b["recipes"]):
        if "width" in r:
            key=json.dumps({k:v for k,v in r.items() if k not in ("arm","join","marked_arms")},sort_keys=True)
            by_group[key].append(i)
    groups=list(by_group.values())
    saved=json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {"numerator_sha256":digest,"groups":0,"rows":0}
    if saved["numerator_sha256"]!=digest:raise ArithmeticError("Native graph replay input changed")
    for k,ids in enumerate(groups[saved["groups"]:],saved["groups"]):
        recs=[b["recipes"][i] for i in ids]
        for j in np.unique(cols//52):
            select=np.flatnonzero(cols//52==j)
            vals=forward_graphs(recs,tuple(b["heights"]),*point(20261208500+int(j)),rule,third,b.get("exchange",0))
            if not np.array_equal(vals[:,cols[select]%52],ref[np.ix_(ids,select)]):
                raise ArithmeticError(("Independent signed graph differs",name,k,int(j)))
        saved.update(groups=k+1,rows=saved["rows"]+len(ids),entries=(saved["rows"]+len(ids))*len(cols))
        dest=checkpoint.with_suffix(".tmp");dest.write_text(json.dumps(saved)+"\n");dest.replace(checkpoint)
        if (k+1)%15==0:print(name,k+1,len(groups),flush=True)
    print(name,saved,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family",choices=FAMILIES,required=True)
    ap.add_argument("--archive",type=Path,required=True)
    ap.add_argument("--detector",type=Path,required=True)
    ap.add_argument("--checkpoint",type=Path,required=True)
    ap.add_argument("--component",type=int,choices=(0,1),default=0)
    args=ap.parse_args()
    run(args.family,args.archive,args.detector,args.checkpoint,args.component)
