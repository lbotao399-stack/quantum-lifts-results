"""Rebuild the saved determinants from literal trace derivatives and diagonal monomials."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import nmod_mat

from low_levels import native
from graded_column import TraceSpace, combine
from review import classical
from review_cartan_dressings import CoordinateCheck
from review_orbit_level import THEOREM_SHA256


def dimensions(data, n, w):
    found = {}
    level = 3*sum(w[:2])+2*sum(w[2:])
    with gzip.open(data, "rt") as stream:
        next(stream)
        for line in stream:
            group, j, *rest = map(int, line.split(","))
            if tuple(rest[:5]) == w:
                y, p, stable, finite, relations = rest[5:]
                if (group, j, stable-finite) != (n, level, relations) or (y,p) in found:
                    raise ValueError("Incorrect native charge or finite identity dimension")
                found[y,p] = stable, finite
    if set(found) != {(y,p) for y in range(sum(w)+1) for p in (-1,1)}:
        raise ValueError("Incomplete cochain dimension inventory")
    return found


def verify_frame(su, space):
    # Reassemble the two parity projections in the full finite trace coordinates.
    bases = {}
    for p, frame in space.parities.items():
        basis = []
        for k in frame.selected:
            orbit = frame.orbits[k]
            first = min(orbit)
            sign, partner = su.conjugate_word(space.words[first])
            raw = Counter({first:1})
            raw[space.index[partner]] += p*sign
            if dict(raw) != orbit:
                raise ArithmeticError("The selected source has an incorrect conjugation sign")
            basis.append(combine(space.projection, orbit))
        bases[p] = basis
    for j, coords in enumerate(space.projection):
        both = Counter()
        for p, frame in space.parities.items():
            both.update(combine(bases[p], frame.project_expression({j:1})))
        if {i:v for i,v in both.items() if v} != coords:
            raise ArithmeticError("Parity coordinates fail in the finite trace basis")


def block_determinant(size, coefficients):
    """Permute a matched square matrix to block triangular form and multiply its determinants."""
    from collections import defaultdict

    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching

    ii = np.fromiter((i for i,_,_ in coefficients),dtype=np.intp,count=len(coefficients))
    jj = np.fromiter((j for _,j,_ in coefficients),dtype=np.intp,count=len(coefficients))
    graph = csr_matrix((np.ones(len(ii),dtype=np.int8),(ii,jj)),shape=(size,size))
    matched = maximum_bipartite_matching(graph,perm_type="row")
    if len(matched) != size or np.any(matched < 0):
        return 0
    # Row matched[j] is put in position j. Its permutation sign is the
    # product of (-1)^(length-1) over its disjoint cycles.
    visited = np.zeros(size,dtype=bool)
    cycles = 0
    for i in range(size):
        if visited[i]:
            continue
        cycles += 1
        while not visited[i]:
            visited[i] = True
            i = matched[i]
    inverse = np.empty(size,dtype=np.intp)
    inverse[matched] = np.arange(size)
    _, labels = connected_components(graph[matched],directed=True,connection="strong")
    vertices = defaultdict(list)
    for i,component in enumerate(labels):
        vertices[component].append(i)
    local = np.empty(size,dtype=np.intp)
    for group in vertices.values():
        local[group] = np.arange(len(group))
    blocks = defaultdict(list)
    for row,j,value in coefficients:
        i = inverse[row]
        if labels[i] == labels[j]:
            blocks[labels[i]].append((int(local[i]),int(local[j]),value))
    determinant = (-1)**((size-cycles)%2)
    for component,group in vertices.items():
        if len(group) == 1:
            ((_,_,value),) = blocks[component]
        else:
            square = nmod_mat(len(group),len(group),1000003)
            for i,j,c in blocks[component]:
                square[i,j] = c
            value = int(square.det())
        determinant = determinant*value % 1000003
    return determinant


def check_minor(witness, height, width, entries):
    rows, cols = witness["rows"], witness["columns"]
    if (len(rows) != len(cols) or len(set(rows)) != len(rows) or len(set(cols)) != len(cols)
            or any(i < 0 or i >= height for i in rows) or any(j < 0 or j >= width for j in cols)):
        raise ValueError("Invalid minor coordinates")
    size = len(rows)
    coefficients = []
    where = {i:k for k,i in enumerate(rows)}
    for k,j in enumerate(cols):
        for i,v in entries[j].items():
            if i in where:
                value = int(v.numerator)*pow(int(v.denominator), -1, 1000003) % 1000003
                if value:
                    coefficients.append((where[i], k, value))
    if size >= 256:
        det = block_determinant(size, coefficients)
    else:
        selected = nmod_mat(size,size,1000003)
        for i,j,value in coefficients:
            selected[i,j] = value
        det = int(selected.det()) if size else 1
    if not det or det != witness["determinant"]:
        raise ArithmeticError("The independently reconstructed minor determinant differs")
    return size


def check_sector(space, target, row, raw, check, w, incoming):
    p = row["parity"]
    frame = space.parities[p]
    origins = [frame.orbits[k] for k in frame.selected]
    width, height = len(origins), len(target.parities[p].selected)
    if (width, incoming) != (row["dimension"], row["incoming"]):
        raise ArithmeticError("Wrong finite dimension or preceding rank")
    entries = []
    for terms in origins:
        full = combine(raw, terms)
        if target.parities[-p].project_expression(full):
            raise ArithmeticError("The literal differential changes conjugation parity")
        entries.append(target.parities[p].project_expression(full))
    outgoing = check_minor(row["differential"], height, width, entries)
    joint = outgoing
    saved = row["cartan_monomials"]
    if len(saved) != len({tuple(k) for k in saved}) or bool(saved) != (row["joint"] is not None):
        raise ValueError("Repeated or unused diagonal functional")
    if saved:
        if p != (-1)**row["length"]:
            raise ArithmeticError("A diagonal functional lies in the wrong parity")
        functionals = {check.monomial(code, (1+sum(w)).bit_length(), row["length"]):k
                       for k,code in enumerate(saved)}
        for j, terms in enumerate(origins):
            polynomial = check.polynomial((space.words[i], c) for i,c in terms.items())
            for m,c in polynomial.items():
                if m in functionals:
                    entries[j][height+functionals[m]] = c
        joint = check_minor(row["joint"], height+len(saved), width, entries)
    kernel_upper = width-incoming-joint
    if not 0 <= kernel_upper == row["kernel_upper"] or joint < outgoing:
        raise ArithmeticError("Inconsistent kernel bound")
    return outgoing, width-incoming-outgoing


def review(repository, data, packet, colour_method="antisymmetrizer"):
    n, w = packet["colours"], tuple(packet["weight"])
    if n not in (3,4) or len(w) != 5 or min(w) < 0 or not any(w):
        raise ValueError("Invalid native nonzero charge")
    cochains = data/f"su{n}-cochains.csv.gz"
    if (packet["cochain_sha256"] != sha256(cochains.read_bytes()).hexdigest()
            or packet["prime"] != 1000003 or packet["level"] != 3*sum(w[:2])+2*sum(w[2:])
            or packet["theorem_sha256"] != THEOREM_SHA256
            or sha256((repository/"algorithms/perturbative_cartan_targets.md").read_bytes()).hexdigest() != THEOREM_SHA256):
        raise ValueError("The input dimensions, theorem or finite field differ")
    dy = dimensions(cochains,n,w)
    ys = range(sum(w)+1)
    if [(s["length"],s["parity"]) for s in packet["sectors"]] != [(y,p) for y in ys for p in (-1,1)]:
        raise ValueError("Missing length or conjugation parity")
    su = native(repository)
    theta = [k for k,v in enumerate(w[2:]) if v]
    letters = [(a,b,t) for a in range(w[0]+1) for b in range(w[1]+1)
               for size in range(len(theta)+1) for t in combinations(theta,size) if a or b or t]
    check = CoordinateCheck(None, n, w, letters)
    space = TraceSpace(su,n,w,0,[dy[0,p] for p in (-1,1)],colour_method)
    incoming = {-1:0, 1:0}
    per_sector = []
    for y in ys:
        target = TraceSpace(su,n,w,y+1,[dy.get((y+1,p),(0,0)) for p in (-1,1)],colour_method)
        verify_frame(su, space)
        raw = [{target.index[other]:v for other,v in classical(word).items()} for word in space.words]
        for row in packet["sectors"][2*y:2*y+2]:
            p = row["parity"]
            incoming[p], upper = check_sector(space, target, row, raw, check, w, incoming[p])
            per_sector.append([y, p, upper])
        space = target
    certified = all(s["kernel_upper"] == 0 for s in packet["sectors"])
    out = dict(colours=n, weight=w, level=packet["level"], kernel_upper=sum(s["kernel_upper"] for s in packet["sectors"]),
               determinants=len(per_sector)+sum(s["joint"] is not None for s in packet["sectors"]))
    if certified:
        if any(h for y,p,h in per_sector if p != (-1)**y):
            raise ArithmeticError("The Cartan kernel bound permits opposite-parity cohomology")
        for p in (-1,1):
            euler = sum((-1)**y*dy[y,p][1] for y in ys)
            if p*euler != sum(h for y,par,h in per_sector if par==p):
                raise ArithmeticError("The modular upper bounds fail to saturate the rational Euler characteristic")
        out.update(cohomology=sum(h for y,p,h in per_sector), sectors=per_sector)
    check.trace.cache_clear()
    check.evaluate.cache_clear()
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--colour-method",choices=("antisymmetrizer","coefficients"),default="antisymmetrizer")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    data = args.certificate.read_bytes()
    result = review(args.repository.resolve(), args.data, json.loads(data),args.colour_method)
    result["certificate_sha256"] = sha256(data).hexdigest()
    if args.out:
        args.out.write_text(json.dumps(result, separators=(",",":"))+"\n")
    print(json.dumps(result), flush=True)
