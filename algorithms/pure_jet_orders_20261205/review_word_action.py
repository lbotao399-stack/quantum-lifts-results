"""Independent ordered-path action with determinant Berezin integrals and fundamental colour indices."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial, prod

from flint import fmpz_mat
from review_fan_moments import direct


def permutation_sign(sequence):
    return (-1)**sum(x > y for i, x in enumerate(sequence) for y in sequence[i+1:])


@lru_cache(16384)
def exterior(fields):
    n = len(fields)-1
    sites = [(j, k) for j, field in enumerate(fields) for k in field]
    surplus = len(sites)-3*n
    if surplus < 0 or any(sum(k in field for field in fields) < n for k in range(3)):
        return ()
    incidence = [[int((i, f) == (j, k))-int((i, f) == (j+1, k)) for i, f in sites]
                 for j in range(n) for k in range(3)]
    input_swaps = sum((1+len(field))*len(later) for j, field in enumerate(fields) for later in fields[j+1:])
    ends = [s for s in sites if s[0] in (0,n)]
    from itertools import combinations
    result = []
    for remaining in combinations(ends, surplus):
        left = tuple(k for j, k in remaining if j == 0)
        right = tuple(k for j, k in remaining if j == n)
        augmented = incidence + [[int(t == s) for t in sites] for s in remaining]
        determinant = int(fmpz_mat(augmented).det())
        if determinant:
            swaps = input_swaps+len(sites)+(len(left)+1)*len(right)
            result.append((determinant * (-1)**swaps, left, right))
    return tuple(result)


@lru_cache(8192)
def dotted(jets):
    n = len(jets)-1
    answer = Counter()
    for split in product(*(product(range(a+1),range(b+1)) for a,b in jets)):
        rest = tuple((a-i,b-j) for (a,b),(i,j) in zip(jets,split,strict=True))
        left = tuple(k for k,(a,b) in enumerate(split) for _ in range(a+b))
        right = tuple(k for k,(a,b) in enumerate(rest) for _ in range(a+b))
        c = direct(n,left,right)/prod(factorial(a)*factorial(b) for a,b in split+rest)
        u,v = map(sum,zip(*split))
        x,y = map(sum,zip(*rest))
        for k in range(n+1):
            first,last = (u+n-k,v+k),(x+k,y+n-k)
            answer[first,last] += c*(-1)**k*comb(n,k)*prod(factorial(j) for j in first+last)
    return tuple((u,v,c) for (u,v),c in answer.items() if c)


@lru_cache(16384)
def colour(lengths, path, rank):
    n, size = len(path)-1, sum(lengths)
    external = tuple(j for j in range(size) if j not in path[1:-1])
    edge = [(2*size+2*k,2*size+2*k+1) for k in range(n)]
    units = {i: (2*i,2*i+1) for i in external}
    vertices = {path[0]:(edge[0],units[path[0]]),path[-1]:(edge[-1][::-1],units[path[-1]])}
    for k in range(1,n):
        vertices[path[k]] = (edge[k-1][::-1],edge[k])
    answer = Counter()
    for bits in range(1<<(n+1)):
        groups = {j:(units[j],) for j in external}
        for k,j in enumerate(path):
            groups[j] = vertices[j][::-1] if (bits>>k)&1 else vertices[j]
        parents = {}
        def root(i):
            parents.setdefault(i,i)
            while parents[i] != i:
                parents[i] = parents[parents[i]]
                i = parents[i]
            return i
        offset = 0
        for length in lengths:
            trace = [m for j in range(offset,offset+length) for m in groups[j]]
            for (_,col),(row,_) in zip(trace,trace[1:]+trace[:1],strict=True):
                parents[root(col)] = root(row)
            offset += length
        ends = {root(2*i): i for i in external}
        if len(ends) != len(external):
            raise ArithmeticError("A colour component joins distinct external row indices")
        next_slot = {i: ends[root(2*i+1)] for i in external}
        visited, cycles = set(), []
        for i in external:
            cycle = []
            while i not in visited:
                visited.add(i)
                cycle.append(i)
                i = next_slot[i]
            if cycle:
                cycles.append(tuple(cycle))
        if all(len(v)>1 for v in cycles):
            free = len({root(i) for i in parents})-len(external)
            answer[tuple(cycles)] += (-1)**bits.bit_count()*rank**free
    return tuple((k,v) for k,v in answer.items() if v)


def ordered_word(word, order, rank):
    from su_trace_adapter_v1 import canonical_multi
    letters = tuple(l for tr in word for l in tr)
    lengths = tuple(map(len,word))
    normalization = Fraction((-1)**(order+1)*2**order,2*(order+1)*factorial(order)**3)
    answer = defaultdict(Fraction)
    for path in permutations(range(len(letters)),order+1):
        flavour = exterior(tuple(letters[j][2] for j in path))
        if not flavour:
            continue
        spectator = tuple(j for j in range(len(letters)) if j not in path)
        input_sign = permutation_sign([j for j in path+spectator if len(letters[j][2]) % 2 == 0])
        positions = (path[0],path[-1])+spectator
        cyclic = colour(lengths,path,rank)
        for det,left,right in flavour:
            fields = list(letters)
            for a,b,value in dotted(tuple(letters[j][:2] for j in path)):
                fields[path[0]],fields[path[-1]] = (*a,left),(*b,right)
                for traces,c in cyclic:
                    written = [positions.index(j) for tr in traces for j in tr if len(fields[j][2]) % 2 == 0]
                    orient,w = canonical_multi(tuple(tuple(fields[j] for j in tr) for tr in traces))
                    if orient:
                        answer[w] += normalization*input_sign*det*value*c*permutation_sign(written)*orient
    return {w:c for w,c in answer.items() if c}
