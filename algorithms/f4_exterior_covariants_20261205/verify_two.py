"""Reconstruct every selected two-marked colour coefficient in forward tensor order."""
import argparse
from collections import defaultdict
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from math import prod
from pathlib import Path
import random
import sys

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "f4_third_jet_injection_20261205"))
from verify_covariants import columns, inputs, sign
from literal_graphs import flags_with_holes
from literal_traces import ForwardWords

P = 1009


def full_words(codes, fields):
    codes = np.unique(codes)
    out = np.zeros((len(codes), 26, 26), dtype=np.uint16)
    if codes[0] == 1:
        out[0] = np.eye(26, dtype=np.uint16)
    keep = np.flatnonzero(codes != 1)
    if len(keep):
        plan = ForwardWords(np.array([], dtype=np.uint32), codes[keep])
        halves = plan.halves(fields)
        for ids, n, m, left, right in plan.splits[1]:
            for at in range(0,len(ids),96):
                key = slice(at,at+96)
                a, b = halves[n][left[key]] % P, halves[m][right[key]] % P
                out[keep[ids[key]]] = (a @ b) % P
    return out


class OrderedTraces:
    def __init__(self, recipes, labels, signs):
        # Store each complete product in its literal order, including every spectator.
        parts = [*map(len, recipes[0]["arms"]), *map(len, recipes[0]["spectators"])]
        self.same = recipes[0]["same_trace"]
        terms = []
        for rec in recipes:
            slots = sum(rec["arms"] + rec["spectators"], [])
            packed = sum(labels[j] << (2*i) for i, j in enumerate(slots))
            keys, ids = np.unique(packed, return_inverse=True)
            coeffs = np.zeros(len(keys), dtype=np.int64)
            np.add.at(coeffs, ids, signs)
            terms.append((keys[coeffs != 0], coeffs[coeffs != 0]))
        keys = np.unique(np.concatenate([k for k, _ in terms]))
        rows = np.concatenate([np.full(len(k), j) for j, (k, _) in enumerate(terms)])
        cols = np.concatenate([np.searchsorted(keys, k) for k, _ in terms])
        self.linear = csr_matrix((np.concatenate([v for _, v in terms]), (rows, cols)),
                                 shape=(len(terms), len(keys)))
        words = []
        for n in parts:
            words.append(4**n + (keys & (4**n-1)))
            keys = keys >> (2*n)
        if np.any(keys):
            raise ArithmeticError("Forward trace word has unused labels")
        self.codes = np.unique(np.concatenate(words))
        self.ids = [np.searchsorted(self.codes, w) for w in words]
        self.pairs, self.back = np.unique(np.stack(self.ids[:2], axis=1), axis=0, return_inverse=True)

    def values(self, fields, fixed, sparse, parity):
        words = full_words(self.codes, fields)
        trace = words.trace(axis1=1, axis2=2, dtype=np.int64) % P
        factor = np.ones(len(self.back), dtype=np.int64)
        for ids in self.ids[2:]:
            factor = factor * trace[ids] % P
        both = np.empty((len(self.pairs), 52), dtype=np.int64)
        for start in range(0,len(self.pairs),128):
            group = slice(start,start+128)
            a, b = (words[i].astype(float) for i in self.pairs[group].T)
            if self.same:
                ab = a @ ((fixed @ b) % P)
                ba = b @ ((fixed @ a) % P)
                dual = ((ab + parity*ba) % P).transpose(0,2,1).reshape(-1,676)
                both[group] = (sparse @ dual.T).T.astype(np.int64) % P
            else:
                def opened(x):
                    dual = x.transpose(0,2,1).reshape(-1,676)
                    return (sparse @ dual.T).T.astype(np.int64) % P
                fixed_a = np.einsum("ij,kji->k", fixed, a).astype(np.int64) % P
                fixed_b = np.einsum("ij,kji->k", fixed, b).astype(np.int64) % P
                both[group] = (opened(a)*fixed_b[:,None] + parity*opened(b)*fixed_a[:,None]) % P
        return self.linear @ (factor[:,None]*both[self.back] % P) % P


def move_axis(tensor, matrix, axis, fast=False):
    perm = [axis, *(j for j in range(tensor.ndim) if j != axis)]
    front = tensor.transpose(perm)
    action = matrix @ front.reshape(26, -1)
    reduced = action-P*np.floor(action/P) if fast else action%P
    return reduced.reshape(front.shape).transpose(np.argsort(perm))


def graph_halves(rec, x, base, literal=True):
    low, up = base[rec["width"]]
    sides = (x.transpose(0,2,1), x)
    @lru_cache(maxsize=28)
    def sided(i, values):
        name = ("left", "right")[i]
        if literal:
            return columns((low,up)[i], rec[name], sides[i], dict(values))
        from covariants import tensor_columns
        return tensor_columns((low,up)[i], rec[name], sides[i], dict(values))
    return sided


def graph_values(recipes, heights, fields, fixed, native, base, parity, flavour=None, halves=None, fast=False):
    rec = recipes[0]
    x = fields.astype(float) % P
    t = fixed.astype(float) % P
    slots, kind = tuple(rec.get("slots", ())), rec.get("product", "")
    sided = graph_halves(rec,x,base) if halves is None else halves
    result = np.zeros((len(recipes),52),dtype=np.int64)
    for selected, rest, phase in flags_with_holes(tuple(heights), slots):
        if flavour is not None:
            selected = [flavour[col][i] for col,i in zip(slots,selected)]
            rest = [tuple(col[i] for i in subset) for col,subset in zip(flavour,rest)]
        left, right = (sided(i,tuple((col,rest[col]) for col, arms in rec[name] if arms))
                       for i,name in enumerate(("left","right")))
        s = [x[j] for j in selected]
        if kind in ("pair", "pair1", "pair2", "separated"):
            if kind == "separated":
                b1 = np.asarray(native @ s[0].T.ravel()).astype(np.int64) % P
                b2 = np.asarray(native @ s[1].T.ravel()).astype(np.int64) % P
                pair = (b1 * int(np.trace(t @ s[1])) + parity*b2*int(np.trace(t @ s[0]))) % P
            else:
                a = s[0] if s else np.eye(26)
                b = s[1] if len(s)>1 else np.eye(26)
                v = a @ ((t @ b)%P) + parity*b @ ((t @ a)%P)
                pair = np.asarray(native @ (v%P).T.ravel()).astype(np.int64) % P
            for j, row in enumerate(recipes):
                scalar = int(np.einsum("i,i->", left.transpose(row["join"]).ravel(), right.ravel())) % P
                result[j] += phase * scalar * pair
            continue
        factor = int(np.trace(s[0] @ s[1])) % P if kind == "gram" else 1
        def operator(key):
            return t if key == "fixed" else s[0]
        @lru_cache(maxsize=20)
        def before(join, ops):
            v = left.transpose(join)
            for arm,key in ops:
                v = move_axis(v,operator(key).T,arm,fast)
            return v
        @lru_cache(maxsize=12)
        def after(ops):
            v = right
            for arm,key in reversed(ops):
                v = move_axis(v,operator(key),arm,fast)
            return v
        def open_word(join, ops):
            where = next(i for i,(_,k) in enumerate(ops) if k=="open")
            axis = ops[where][0]
            l = np.moveaxis(before(join,ops[:where]),axis,0).reshape(26,-1)
            u = np.moveaxis(after(ops[where+1:]),axis,0).reshape(26,-1)
            # Sum over every other original colour before evaluating the open 26-by-26 matrix.
            # The longest scalar product here has 26^3 terms below 1009^2.
            contracted = l @ u.T if fast else np.einsum("jm,im->ij",u,l)
            dual = (contracted.astype(np.int64) % P).ravel()
            return np.asarray(native @ dual) % P
        for j,row in enumerate(recipes):
            join = tuple(row["join"])
            if kind == "test":
                bare = open_word(join, ((row["arm"],"open"),))
                scalar = int(np.trace(t @ s[0])) % P
                trace_vec = np.asarray(native @ s[0].T.ravel()).astype(np.int64) % P
                r = move_axis(right,t,row["arm"],fast)
                graph = int(left.transpose(join).ravel() @ r.ravel()) % P
                entry = trace_vec*graph + parity*bare*scalar
            else:
                a,b = row["marked_arms"]
                between = ((row["bridge_arm"],"x"),) if kind == "bridge" else ()
                uv = ((a,"open"),) + between + ((b,"fixed"),)
                vu = ((a,"fixed"),) + between + ((b,"open"),)
                entry = open_word(join,uv) + parity*open_word(join,vu)
            result[j] += phase * factor * (entry % P)
        before.cache_clear()
        after.cache_clear()
    if halves is None:
        sided.cache_clear()
    return result % P


def check(packet, kind, checkpoint):
    raw = packet.read_bytes()
    data = json.loads(gzip.decompress(raw))
    parity, heights = data["exchange"], tuple(data["heights"])
    full, bases = inputs()
    bases = {w: (l.astype(float), u.astype(float)) for w,(l,u) in bases.items()}
    native = csr_matrix(full.reshape(52,-1))
    points = []
    for seed in data["seeds"]:
        rng = random.Random(seed)
        five = np.stack([sum(rng.randrange(-3,4)*m for m in full) for _ in range(5)])
        points.append((five[:4],five[4]))
    expected = np.asarray(data["rows"],dtype=np.uint16)
    n, pivots = len(data["recipes"]), data["pivots"]
    if expected.shape != (n,len(points)*52) or n != data["dimension"] or len(pivots) != len(set(pivots)) or len(pivots) != n:
        raise ArithmeticError("Incomplete exterior basis")
    minor = np.ascontiguousarray(expected[:,pivots])
    det = int(nmod_mat(n,n,memoryview(minor.ravel()),P).det())
    if not det or det != data["determinant"]:
        raise ArithmeticError("Exterior native minor failed")
    groups = defaultdict(list)
    for i,rec in enumerate(data["recipes"]):
        if kind == "traces" and "arms" in rec:
            key = rec["same_trace"],tuple(map(len,rec["arms"])),tuple(map(len,rec["spectators"]))
            groups[key].append(i)
        elif kind == "graphs" and "width" in rec:
            key = {k:v for k,v in rec.items() if k not in ("join","arm","marked_arms")}
            groups[json.dumps(key,sort_keys=True)].append(i)
    flags = list(product(*(permutations(range(n)) for n in heights)))
    labels = np.array([sum(v,()) for v in flags],dtype=np.uint32).T
    signs = np.array([prod(sign(p) for p in v) for v in flags],dtype=np.int64)
    chunks = []
    for ids in groups.values():
        limit = 64 if kind=="traces" else len(ids)
        chunks.extend(ids[i:i+limit] for i in range(0,len(ids),limit))
    pin = {"packet_sha256":sha256(raw).hexdigest(),"kind":kind,"determinant":det}
    saved = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**pin,"groups":0,"rows":0,"entries":0}
    if any(saved[k] != v for k,v in pin.items()):
        raise ValueError("Exterior checkpoint inputs changed")
    for k,ids in enumerate(chunks[saved["groups"]:],saved["groups"]):
        records = [data["recipes"][i] for i in ids]
        plan = OrderedTraces(records,labels,signs) if kind=="traces" else None
        for j,(first,fixed) in enumerate(points):
            values = (plan.values(first,fixed,native,parity) if plan else
                      graph_values(records,heights,first,fixed,native,bases,parity))
            if not np.array_equal(values,expected[ids,j*52:(j+1)*52]):
                raise ArithmeticError(("Exterior native colour mismatch",kind,k,j,ids[0]))
        saved["groups"] = k+1
        saved["rows"] += len(ids)
        saved["entries"] += len(ids)*expected.shape[1]
        tmp = checkpoint.with_suffix(".tmp")
        tmp.write_text(json.dumps(saved,indent=2)+"\n")
        tmp.replace(checkpoint)
        if (k+1)%20 == 0:
            print(kind,k+1,len(chunks),saved["rows"],flush=True)
    return saved


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet", type=Path, required=True)
    ap.add_argument("--kind", choices=("traces","graphs"), required=True)
    ap.add_argument("--checkpoint", type=Path, required=True)
    args = ap.parse_args()
    print(json.dumps(check(args.packet,args.kind,args.checkpoint)))
