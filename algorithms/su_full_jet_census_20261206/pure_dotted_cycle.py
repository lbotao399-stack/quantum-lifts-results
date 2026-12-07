"""Search the selected pure-dotted highest weight for a rational Cartan-detected cycle."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
import json
from math import factorial
from pathlib import Path
from random import Random

from flint import fmpq_mat
import numpy as np

from cartan_dressings import Diagonal
from cartan_target_ranks import residue
from degree_ten_census import digest, read
from graded_column import TraceSpace, combine
from low_levels import finite_sector, native


def diagonal_lengths(n, a, b):
    values = {(0,0,0)}
    for i,j in product(range(a+1),range(b+1)):
        if i or j:
            values.update((u+k*i,v+k*j,y+k) for u,v,y in tuple(values)
                          for k in range(1,n) if u+k*i <= a and v+k*j <= b)
    return sorted(y for i,j,y in values if (i,j)==(a,b))


def profiles(total, length, minimum=1):
    if length == 1:
        if total >= minimum:
            yield (total,)
        return
    for k in range(minimum,total//length+1):
        for rest in profiles(total-k,length-1,k):
            yield (k,*rest)


def generator(su, degrees, b, rng, parity=-1):
    # Contract b pairs of dotted slots with the alternating invariant. The
    # unpaired slots are upper-weight directions. A self-pair vanishes.
    slots = [j for j,k in enumerate(degrees) for _ in range(k)]
    rng.shuffle(slots)
    pairs = list(zip(slots[:2*b:2],slots[1:2*b:2],strict=True))
    if any(i==j for i,j in pairs):
        return {}
    length = len(degrees)
    order = list(range(length))
    rng.shuffle(order)
    if any(i==j for i,j in enumerate(order)):
        return {}
    traces = []
    unseen = set(range(length))
    while unseen:
        cycle = []
        i = min(unseen)
        while i in unseen:
            unseen.remove(i)
            cycle.append(i)
            i = order[i]
        traces.append(cycle)
    result = Counter()
    for mask in range(1<<b):
        minus = [0]*length
        for k,edge in enumerate(pairs):
            minus[edge[(mask>>k)&1]] += 1
        letters = [(v-j,j,()) for v,j in zip(degrees,minus,strict=True)]
        # The trace adapter uses divided Taylor coefficients, whereas each
        # contracted slot differentiates the corresponding undivided letter.
        coefficient = (-1)**mask.bit_count()
        for i,j,_ in letters:
            coefficient *= factorial(i)*factorial(j)
        sign,word = su.canonical_multi(tuple(tuple(letters[i] for i in tr) for tr in traces))
        if sign:
            result[word] += sign*coefficient
    return su.parity_project({w:c for w,c in result.items() if c},parity)


def exact_cycle(rows, expressions, actions, candidate, action):
    square = fmpq_mat([[v.get(i,0) for v in actions] for i in rows])
    rhs = fmpq_mat([[action.get(i,0)] for i in rows])
    coefficients = square.solve(rhs) if rows else fmpq_mat(0,1)
    vector = {j:coefficients[j,0] for j in range(len(rows)) if coefficients[j,0]}
    if combine(actions,vector) != action:
        raise ArithmeticError("The modular dependency fails over the rationals")
    trace = Counter(candidate)
    trace.subtract(combine(expressions,vector))
    return {w:c for w,c in trace.items() if c}


def search(su, n, weight, length, indices, frame, limit):
    a,b = weight[:2]
    diagonal = Diagonal(n,weight)

    @lru_cache(maxsize=16384)
    def word_image(word):
        raw = {indices[w]:c for w,c in su.differential({word:1}).items()}
        return frame.project_expression(raw)

    shapes = list(profiles(a+b,length))
    if not shapes:
        raise ValueError("No derivative profiles at this length")
    height = len(frame.selected)
    rng = Random(230819)
    pivots, rows, expressions, actions = [], [], [], []
    cartan_keys = {}
    reduced_cartans = []
    prime = 1000003
    for attempt in range(limit):
        candidate = generator(su,shapes[attempt%len(shapes)],b,rng)
        if not candidate:
            continue
        action, restriction = Counter(), diagonal.expression(candidate)
        for w,c in candidate.items():
            for i,v in word_image(w).items():
                action[i] += c*v
        action = {i:c for i,c in action.items() if c}
        column = np.zeros(height,dtype=np.int64)
        for i,v in action.items():
            column[i] = residue(v)
        for key in restriction:
            cartan_keys.setdefault(key,len(cartan_keys))
        cartan = np.zeros(len(cartan_keys),dtype=np.int64)
        for key,v in restriction.items():
            cartan[cartan_keys[key]] = residue(v)
        for i,base,diag in zip(rows,pivots,reduced_cartans,strict=True):
            if factor := int(column[i]):
                column = (column-factor*base) % prime
                cartan[:len(diag)] = (cartan[:len(diag)]-factor*diag) % prime
        nonzero = np.flatnonzero(column)
        if nonzero.size:
            i = int(nonzero[0])
            inverse = pow(int(column[i]),-1,prime)
            rows.append(i)
            pivots.append((column*inverse)%prime)
            reduced_cartans.append((cartan*inverse)%prime)
            actions.append(action)
            expressions.append(candidate)
        elif np.any(cartan):
            trace = exact_cycle(rows,expressions,actions,candidate,action)
            raw = su.differential(trace)
            if frame.project_expression({indices[w]:c for w,c in raw.items()}):
                raise ArithmeticError("The reconstructed trace is not closed")
            restricted = diagonal.expression(trace)
            if not restricted or su.conjugate(trace) != {w:-c for w,c in trace.items()}:
                raise ArithmeticError("The rational trace fails its parity or diagonal test")
            return dict(attempts=attempt+1,independent_images=len(rows),
                        trace=[[w,str(c)] for w,c in sorted(trace.items())],
                        unreduced_terms=len(raw),cartan=[[key,str(v)] for key,v in sorted(restricted.items())])
    raise ArithmeticError(("Search limit exhausted",length,len(rows)))


def calculate(repository, scan_path, limit):
    screen = read(scan_path)
    a,b = screen["selected"]
    n = screen["colours"]
    weight = (a,b,0,0,0)
    selected, = (r for r in screen["charges"] if r["dotted"]==[a,b])
    lengths = [y for y in diagonal_lengths(n,a,b) if y%2]
    length = max(lengths)
    row = selected["length_dimensions"][length+1]
    su = native(repository)
    target = TraceSpace(su,n,weight,length+1,[(row[2],row[0]),(row[3],row[1])],"coefficients")
    indices,frame = target.index,target.parities[-1]
    del target
    finite_sector.cache_clear()
    print("Target frame",len(indices),len(frame.selected),flush=True)
    result = search(su,n,weight,length,indices,frame,limit)
    return dict(scan_sha256=digest(scan_path),colours=n,weight=weight,length=length,
                potential_odd_cartan_lengths=lengths,sector_parity=-1,**result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--scan",type=Path,required=True)
    p.add_argument("--limit",type=int,default=100000)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = p.parse_args()
    result = calculate(args.repository.resolve(),args.scan,args.limit)
    raw = (json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The rational discovery certificate differs")
    print(result["length"],len(result["trace"]),result["unreduced_terms"],len(result["cartan"]),flush=True)
