"""Rebuild all trace actions and certify the full kernel and every zero incoming map of a pure two-jet target."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
from itertools import accumulate as partial_sums
import json
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat

from correction_system import HERE
from pipeline import encoded, frame
from review import classical
from review_colour_frames import verify_type
from review_counts import content_inventory, singlets
from review_word_action import ordered_word
from trace_relations import TraceSpace


def data(path):
    packet = json.loads(gzip.decompress(path.read_bytes()))
    if sha256(encoded(packet["body"])).hexdigest() != packet["sha256"]:
        raise ValueError("A published native action changed")
    return packet["body"]["data"]


def classify(space, weight, size, rank, checked):
    inventories = content_inventory(weight, size) if 2 <= size <= sum(weight) else set()
    kinds = Counter(tuple(sorted((m,len(l[2])%2 == 0) for l,m in Counter(c).items())) for c in inventories)
    finite = formal = 0
    for profile, multiplicity in kinds.items():
        if profile not in checked:
            receipt = verify_type(rank, profile)
            if receipt["finite"] != singlets(rank, profile):
                raise ArithmeticError("The exact symmetric-group and Weyl characters disagree")
            checked[profile] = receipt
        finite += multiplicity * checked[profile]["finite"]
        formal += multiplicity * checked[profile]["formal"]
    present = {tuple(sorted(l for tr in w for l in tr)) for w in space.all_words}
    if (not present <= inventories or len(space.basis) != finite or len(space.all_words) != formal):
        raise ArithmeticError("Independent word or charge census differs")
    return [formal, finite]


def verify_action(a, src, dest, order, colours):
    from su_quantum_integer_v1 import reference
    from su_trace_adapter_v1 import canonical
    expected = [{} for _ in src.all_words]
    for i,j,c in a["formal"]["entries"]:
        expected[j][dest.all_words[i]] = Fraction(c)
    if a["formal"]["shape"] != [len(dest.all_words),len(src.all_words)]:
        raise ArithmeticError("Incomplete stable trace matrices")
    finite = [{} for _ in src.basis]
    for i,j,c in a["finite"]["entries"]:
        finite[j][i] = Fraction(c)
    if a["finite"]["shape"] != [len(dest.basis),len(src.basis)]:
        raise ArithmeticError("Incomplete finite trace matrices")
    for j,w in enumerate(src.all_words):
        if order == 0:
            computed = classical(w)
        elif sum(map(len,w)) < order+1:
            computed = {}
        elif order <= 2:
            computed = canonical(reference({w:1},order,colours))
        else:
            computed = ordered_word(w,order,colours)
        if computed != expected[j]:
            raise ArithmeticError(f"Independent ordered trace Q{order} fails on source {j}")
        difference = defaultdict(Fraction)
        for v,c in computed.items():
            for i,aij in dest.finite[v]:
                difference[i] += c*aij
        for k,c in src.finite[w]:
            for i,aik in finite[k].items():
                difference[i] -= c*aik
        if any(difference.values()):
            raise ArithmeticError("The two finite-colour evaluations disagree")
    return finite


@cache
def residue(c):
    return c.numerator * pow(c.denominator,-1,1000033) % 1000033


def insert_rows(basis, rows):
    for original in rows:
        r = {j: residue(c) for j,c in original.items() if residue(c)}
        while r:
            j = max(r)
            c = r.pop(j)
            if j not in basis:
                d = pow(c,-1,1000033)
                basis[j] = [(k,d*v%1000033) for k,v in r.items()]
                break
            for k,v in basis[j]:
                a = (r.get(k,0)-c*v)%1000033
                if a:
                    r[k] = a
                elif k in r:
                    del r[k]


def verify(repository, directory, n):
    frame(repository)
    rank = 3
    record = json.loads((directory/"result.json").read_bytes())
    if record["group"] != "SU(3)" or record["target_grade"] != n:
        raise ValueError("Expected the terminal three-colour pure-jet problem")
    sources, targets, checked, sizes = [], [], {}, []
    for g in range(n+1):
        weight = [g,g,n-g,n-g,n-g]
        s, t = n+1-g, n+2-g
        if record["interval"][g] != {"weight":weight,"source_length":s,"target_length":t}:
            raise ValueError("The native charge interval differs")
        sources.append(TraceSpace(rank,weight,s))
        targets.append(TraceSpace(rank,weight,t))
        sizes.append([classify(sources[-1],weight,s,rank,checked),
                      classify(targets[-1],weight,t,rank,checked)])
    s = [0, *partial_sums(len(v.basis) for v in sources)]
    t = [0, *partial_sums(len(v.basis) for v in targets)]
    rows = [{} for _ in range(t[-1])]
    terminal_ranks, nonzero, words = [], 0, 0
    for i,dest in enumerate(targets):
        for j,src in enumerate(sources[:i+1]):
            if not src.all_words:
                continue
            a = data(directory / f"Q{i-j}-{j}.json.gz")
            finite = verify_action(a,src,dest,i-j,rank)
            for k,col in enumerate(finite):
                for l,c in col.items():
                    rows[t[i]+l][s[j]+k] = c
            nonzero += len(a["formal"]["entries"])
            words += len(src.all_words)
            if i == n:
                matrix = fmpq_mat(len(dest.basis),len(src.basis))
                for k,col in enumerate(finite):
                    for l,c in col.items():
                        matrix[l,k] = str(c)
                terminal_ranks.append([i-j,matrix.rank()])
            print("verified", i,j,flush=True)
    next_space = TraceSpace(rank,[n,n,0,0,0],3)
    classify(next_space,[n,n,0,0,0],3,rank,checked)
    outgoing = verify_action(data(directory/"outgoing-Q0.json.gz"),targets[-1],next_space,0,rank)
    classical_matrix = fmpq_mat(len(next_space.basis),len(targets[-1].basis))
    for j,col in enumerate(outgoing):
        for i,c in col.items():
            classical_matrix[i,j] = str(c)
    dimension = classical_matrix.ncols()-classical_matrix.rank()
    free = record["free_columns"]
    h = [{} for _ in range(s[-1])]
    if record["homogeneous"]["shape"] != [s[-1],len(free)]:
        raise ArithmeticError("Invalid kernel dimensions")
    for i,j,c in record["homogeneous"]["entries"]:
        h[i][j] = Fraction(c)
    if [h[i] for i in free] != [{j:1} for j in range(len(free))]:
        raise ArithmeticError("The full rational kernel lost a free coordinate")
    for r in rows:
        test = defaultdict(Fraction)
        for j,c in r.items():
            for k,v in h[j].items():
                test[k] += c*v
        if any(test.values()):
            raise ArithmeticError("An independently rebuilt native row rejects a kernel vector")
    basis = {}
    insert_rows(basis,rows[:t[n]])
    lower_pivots = tuple(basis)
    insert_rows(basis,rows[t[n]:])
    if len(basis)+len(free) != s[-1]:
        raise ArithmeticError("Modular rank and rational kernel do not meet")
    suffix = []
    for start in range(n,-1,-1):
        restriction = fmpq_mat(s[start],len(free))
        for i in range(s[start]):
            for k,c in h[i].items():
                restriction[i,k] = str(c)
        suffix_nullity = len(free)-restriction.rank()
        required = s[-1]-s[start]-suffix_nullity
        if (sum(j>=s[start] for j in lower_pivots) != required or
                sum(j>=s[start] for j in basis) != required):
            raise ArithmeticError("The complete last equation increases an allowed suffix rank")
        suffix.append({"order":n-start,"variables":s[-1]-s[start],"rank":required,"free":suffix_nullity})
    if record["terminal_class_dimensions"] != [dimension]*(n+1) or dimension != 1:
        raise ArithmeticError("Incorrect permanent dimension")
    return {"orders":n,"sizes":sizes,"trace_types":[checked[k] for k in sorted(checked)],
            "literal_trace_values":sum(v["verified_trace_values"] for v in checked.values()),
            "source_words_checked":words,"formal_nonzero_coefficients":nonzero,
            "terminal_action_ranks":terminal_ranks,"original_rows":t[-1],"columns":s[-1],
            "modular_rank":len(basis),"rational_nullity":len(free),"suffixes":suffix,
            "terminal_class_dimensions":[dimension]*(n+1)}


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--packet", type=Path, required=True)
    p.add_argument("--order", type=int, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.write_bytes(encoded(verify(args.repository.resolve(),args.packet,args.order)))
