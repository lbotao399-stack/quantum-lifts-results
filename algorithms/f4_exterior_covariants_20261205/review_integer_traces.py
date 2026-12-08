"""Independent forward-word integer replay of all marked-trace images on the rational detector."""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from incoming_matrix import FAMILIES, HERE, source
from flavour import highest_two
from coupling import highest
from integer_frame import COMMON_DENOMINATOR, FIRST, first_fields
from literal_traces import ForwardWords
from rational_image import native_data
from verify_native import sign


def original_rules(bank, third, residual=(2, 3)):
    shape = tuple(map(int, bank["shape"]))
    result = Counter()
    if third:
        for c, z, cols in highest(shape, 3)["terms"]:
            for i in range(3):
                first, second, last = z[i:] + z[:i]
                if tuple(sorted((second, last))) == residual:
                    result[tuple(map(tuple, cols)) + ((first,),)] += c * (1 if second < last else -1)
    else:
        parity = bank["exchange"]
        for c, (p, q), cols in highest_two(shape, parity)["terms"]:
            # Extract both placements of the two odd test parameters before exchanging their colours.
            if tuple(q) == residual:
                result[tuple(map(tuple, cols)) + (tuple(p),)] += c
            if tuple(p) == residual:
                result[tuple(map(tuple, cols)) + (tuple(q),)] -= c * parity
    return {k:v for k,v in result.items() if v}


def replace_flavour(rules, old, new):
    """Differentiate each alternating first-jet column and the inserted colour bracket."""
    result = Counter()
    for columns, weight in rules.items():
        for i, column in enumerate(columns):
            if old not in column or new in column:
                continue
            changed = tuple(new if v == old else v for v in column)
            ordered = columns[:i] + (tuple(sorted(changed)),) + columns[i+1:]
            result[ordered] += sign(changed) * weight
    return result


def component_rules(bank, third, component):
    first = original_rules(bank, third)
    if component == 0:
        return first
    second = Counter({k: 4*v for k, v in original_rules(bank, third, (1, 2)).items()})
    second.subtract(replace_flavour(first, 1, 3))
    second.subtract(replace_flavour(replace_flavour(first, 1, 2), 2, 3))
    return {k: v for k, v in second.items() if v}


def flags(rule):
    assignments, weights = [], []
    for term, c in rule.items():
        for actual in product(*(permutations(col) for col in term[:-1])):
            assignments.append(sum(actual, ()) + term[-1])
            weights.append(c * np.prod([sign(v) for v in actual]))
    return np.asarray(assignments, dtype=np.uint32).T, np.asarray(weights, dtype=np.int64)


def placements(rec, degree, third, parity, middle=False):
    if middle:
        tail, spectators = rec["traces"]
        yield 1, [[-1, *tail], *spectators]
        return
    if third:
        tail, spectators = rec["traces"]
        for signed, word in ((1, [degree, -1] + tail), (-1, [-1, degree] + tail)):
            yield signed, [word, *spectators]
        return
    a, b = rec["arms"]
    for sign_mark, mark, other in ((1, -3, -1), (parity, -1, -3)):
        original = ([[mark, *a, other, *b]] if rec["same_trace"] else [[mark, *a], [other, *b]])
        for sign_order, ordered in ((1, [degree, degree+1]), (-1, [degree+1, degree])):
            ordered_words = [[v for j in word for v in (ordered if j == -3 else [j])] for word in original]
            yield sign_mark*sign_order, [*ordered_words, *rec["spectators"]]


def ordered_parts(words):
    marked = next(i for i, w in enumerate(words) if -1 in w)
    opened = words[marked]
    k = opened.index(-1)
    tail = opened[k+1:] + opened[:k]
    return [tail, *sorted((w for i,w in enumerate(words) if i != marked), key=len)]


def compile_rows(recs, labels, signs, degree, third, parity, middle=False):
    by_lengths = defaultdict(list)
    for j, rec in enumerate(recs):
        for c, words in placements(rec, degree, third, parity, middle):
            parts = ordered_parts(words)
            key = tuple(map(len, parts))
            packed = np.zeros(labels.shape[1], dtype=np.uint32)
            for n, slot in enumerate(sum(parts, [])):
                packed |= labels[slot] << (2*n)
            keys, inverse = np.unique(packed, return_inverse=True)
            amounts = np.zeros(len(keys), dtype=np.int64)
            np.add.at(amounts, inverse, signs*c)
            nz = amounts != 0
            by_lengths[key].append((j, keys[nz], amounts[nz]))
    plans = []
    for lengths, entries in by_lengths.items():
        unique = np.unique(np.concatenate([k for _,k,_ in entries]))
        if not len(unique):
            continue
        rows = np.concatenate([np.full(len(keys),j) for j,keys,w in entries])
        cols = np.concatenate([np.searchsorted(unique,keys) for j,keys,w in entries])
        values = np.concatenate([w for j,k,w in entries])
        coeff = csr_matrix((values,(rows,cols)),shape=(len(recs),len(unique)))
        words = []
        for n in lengths:
            words.append(4**n + (unique & (4**n-1)))
            unique = unique >> (2*n)
        if np.any(unique):
            raise ArithmeticError("Unconsumed colour labels")
        opened, open_ids = np.unique(words[0],return_inverse=True)
        closed = np.unique(np.concatenate(words[1:])) if len(words)>1 else np.array([],dtype=np.uint32)
        plans.append((coeff, ForwardWords(closed, opened), open_ids, [np.searchsorted(closed,z) for z in words[1:]]))
    return plans


def maxabs(a):
    return max(abs(int(a.min(initial=0))), abs(int(a.max(initial=0))))


@cache
def sparse_generators():
    native, _ = native_data()
    return csr_matrix(native.reshape(52, 676))


def ordered_values(plan, fields, native):
    coeff, words, open_ids, closed_ids = plan
    halves = words.halves(fields)
    numerical = []
    for opened, splits in enumerate(words.splits):
        count = sum(len(ids) for ids,*_ in splits)
        values = np.zeros((count,52) if opened else count, dtype=np.int64)
        for ids,n,m,lp,rp in splits:
            for start in range(0,len(ids),128):
                take = slice(start,start+128)
                a,b = halves[n][lp[take]], halves[m][rp[take]]
                if 676*maxabs(a)*maxabs(b) >= 2**53:
                    raise OverflowError("Forward sparse-point word bound failed")
                if opened:
                    dual = (a@b).transpose(0,2,1).reshape(-1,676).astype(np.int64)
                    if 676*maxabs(native)*maxabs(dual)>=2**62:
                        raise OverflowError("Native trace insertion bound failed")
                    value = (sparse_generators() @ dual.T).T
                else:
                    value = np.einsum("kij,kji->k",a,b).astype(np.int64)
                values[ids[take]] = value
        numerical.append(values)
    closed, opened = numerical
    maximum = maxabs(opened)
    for idx in closed_ids:
        maximum *= maxabs(closed[idx])
    if maximum * int(abs(coeff).sum(axis=1).max()) >= 2**62:
        factors = np.ones(len(open_ids), dtype=object)
        for idx in closed_ids:
            factors *= closed[idx]
        vals = opened[open_ids].astype(object) * factors[:, None]
        return np.stack([row.data.astype(object) @ vals[row.indices]
                         for row in (coeff.getrow(i) for i in range(coeff.shape[0]))])
    factor = np.ones(len(open_ids), dtype=np.int64)
    for idx in closed_ids:
        factor *= closed[idx]
    return coeff @ (opened[open_ids] * factor[:,None])


def run(name, archive, detector, checkpoint, component=0):
    bank = json.loads(gzip.decompress(source(name,HERE/"data").read_bytes()))
    third, heights = name.startswith("third-"),tuple(bank["heights"])
    rule = component_rules(bank, third, component)
    labels, signs = flags(rule)
    d = json.loads(gzip.decompress(detector.read_bytes()))
    cols = np.array(d["point_colour_columns"])
    ref = np.frombuffer(gzip.decompress(archive.read_bytes()), dtype="<i8").reshape(len(bank["recipes"]),len(cols))
    trace_groups = defaultdict(list)
    for i,rec in enumerate(bank["recipes"]):
        if third and "traces" in rec:
            a,bc=rec["traces"]
            trace_groups[len(a),tuple(map(len,bc))].append(i)
        if not third and "arms" in rec:
            trace_groups[rec["same_trace"],tuple(map(len,rec["arms"])),tuple(map(len,rec["spectators"]))].append(i)
    chunks = [group[j:j+24] for group in trace_groups.values() for j in range(0,len(group),24)]
    from hashlib import sha256
    src_hash=sha256(ref.tobytes()).hexdigest()
    saved=json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {"numerator_sha256":src_hash,"chunks":0,"rows":0}
    if saved["numerator_sha256"] != src_hash:
        raise ArithmeticError("Trace replay checkpoint belongs to different native numerators")
    native,_ = native_data()
    for k,ids in enumerate(chunks[saved["chunks"]:],saved["chunks"]):
        plans=compile_rows([bank["recipes"][i] for i in ids],labels,signs,sum(heights),third,bank.get("exchange",0))
        for j in np.unique(cols//52):
            select=np.flatnonzero(cols//52==j)
            x=first_fields(FIRST+int(j))
            actual=np.zeros((len(ids),52),dtype=object)
            for plan in plans:
                actual += ordered_values(plan,x,native).astype(object)
            if not np.array_equal(COMMON_DENOMINATOR*actual[:,cols[select]%52],ref[np.ix_(ids,select)]):
                raise ArithmeticError(("Independent forward trace mismatch",name,k,int(j)))
        saved.update(chunks=k+1,rows=saved["rows"]+len(ids),entries=(saved["rows"]+len(ids))*len(cols))
        temp=checkpoint.with_suffix(".tmp");temp.write_text(json.dumps(saved)+"\n");temp.replace(checkpoint)
        if (k+1)%20==0: print(name,k+1,len(chunks),flush=True)
    print(name,saved,flush=True)


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family",choices=FAMILIES,required=True)
    ap.add_argument("--archive",type=Path,required=True)
    ap.add_argument("--detector",type=Path,required=True)
    ap.add_argument("--checkpoint",type=Path,required=True)
    ap.add_argument("--component",type=int,choices=(0,1),default=0)
    args=ap.parse_args()
    run(args.family,args.archive,args.detector,args.checkpoint,args.component)
