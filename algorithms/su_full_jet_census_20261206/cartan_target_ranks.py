"""Bound the kernel of classical Cartan restriction using two native rank minors."""
import argparse
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path

from flint import nmod_mat

from cartan_dressings import Diagonal, PRIME, pivot_indices
from graded_column import TraceSpace, combine
from low_levels import native
from orbit_level import dimensions
from review_low_levels import content
from review_orbit_level import THEOREM_SHA256


def residue(value):
    if isinstance(value, int):
        return value % PRIME
    return int(value.p) * pow(int(value.q), -1, PRIME) % PRIME


def subdet(matrix, rows, columns):
    if len(rows) != len(columns):
        raise ValueError("A determinant must be square")
    if not rows:
        return 1
    return int(nmod_mat([[matrix[i, j] for j in columns] for i in rows], PRIME).det())


def minor(matrix):
    rows = pivot_indices(matrix.transpose())
    columns = pivot_indices(matrix)
    determinant = subdet(matrix, rows, columns)
    if not determinant:
        raise ArithmeticError("Singular rank witness")
    return dict(rows=rows, columns=columns, determinant=determinant)


def cartan_rows(diagonal, space, parity, length):
    # A basis element is w + parity * C(w). On diagonal fields C(w) = (-1)^length w.
    frame = space.parities[parity]
    if parity != (-1)**length:
        return []
    leading = [space.words[min(frame.orbits[i])] for i in frame.selected]
    selected = []
    for _, group in groupby(enumerate(leading), key=lambda pair: content(pair[1])):
        items = list(group)
        polys = [diagonal.word(word) for _, word in items]
        keys = sorted(set().union(*(p.keys() for p in polys)))
        if not keys:
            continue
        coords = nmod_mat([[2*p.get(k, 0) % PRIME for k in keys] for p in polys], PRIME)
        for k in pivot_indices(coords):
            entries = [(j, int(coords[i, k])) for i, (j, _) in enumerate(items) if coords[i, k]]
            selected.append((keys[k], entries))
    return selected


def column_minor(height, columns, sparse):
    if sparse:
        from sparse_minor import minor as sparse_minor
        return sparse_minor(height, columns)
    matrix = nmod_mat(height,len(columns),PRIME)
    for j,col in enumerate(columns):
        for i,value in col.items():
            matrix[i,j] = value
    return minor(matrix)


def finite_columns(su, space, target, parity):
    origin = space.parities[parity]
    after = target.parities[parity]
    for index in origin.selected:
        source = {space.words[i]: c for i, c in origin.orbits[index].items()}
        raw = {target.index[w]: c for w, c in su.differential(source).items()}
        yield combine(after.project, after.eigen_coordinates(raw))


def measure(diagonal, space, target, parity, length, columns, incoming, sparse=False):
    width = len(space.parities[parity].selected)
    height = len(target.parities[parity].selected)
    reduced = [{i:residue(value) for i,value in col.items()} for col in columns]
    classical = column_minor(height,reduced,sparse)
    gap = width - incoming - len(classical["rows"])
    if gap < 0:
        raise ArithmeticError("Adjacent classical ranks exceed the finite dimension")
    record = dict(length=length, parity=parity, dimension=width, incoming=incoming,
                  differential=classical, cartan_monomials=[], joint=None, kernel_upper=gap)
    if gap:
        rows = cartan_rows(diagonal, space, parity, length)
        if rows:
            for i, (_, entries) in enumerate(rows, start=height):
                for j, c in entries:
                    reduced[j][i] = c
            witness = column_minor(height+len(rows),reduced,sparse)
            # Save only the diagonal functionals used in the joint minor.
            used = [i-height for i in witness["rows"] if i >= height]
            if used:
                record["cartan_monomials"] = [rows[i][0] for i in used]
                witness["rows"] = ([i for i in witness["rows"] if i < height] +
                                   list(range(height, height+len(used))))
                record["joint"] = witness
                record["kernel_upper"] = width - incoming - len(witness["rows"])
    if record["kernel_upper"] < 0:
        raise ArithmeticError("The diagonal measurements do not kill the incoming boundaries")
    return record


def compute(repository, data, n, w, colour_method="antisymmetrizer"):
    if min(w) < 0 or len(w) != 5:
        raise ValueError("Expected five nonnegative native degrees")
    if sha256((repository/"algorithms/perturbative_cartan_targets.md").read_bytes()).hexdigest() != THEOREM_SHA256:
        raise ValueError("The pagewise Cartan theorem differs from the pinned source")
    level = 3*sum(w[:2])+2*sum(w[2:])
    dy = dimensions(data, n, level)[w]
    su = native(repository)
    diagonal = Diagonal(n, w)
    space = TraceSpace(su, n, w, 0, [dy[0,p] for p in (-1,1)], colour_method)
    incoming = {-1:0, 1:0}
    sectors = []
    for y in range(sum(w)+1):
        target = TraceSpace(su, n, w, y+1, [dy.get((y+1,p), (0,0)) for p in (-1,1)], colour_method)
        for parity in (-1,1):
            columns = finite_columns(su, space, target, parity)
            row = measure(diagonal, space, target, parity, y, columns, incoming[parity],
                          sparse=colour_method=="coefficients")
            incoming[parity] = len(row["differential"]["rows"])
            sectors.append(row)
        print(n, w, y, [(s["dimension"], s["incoming"], len(s["differential"]["rows"]),
                          s["kernel_upper"]) for s in sectors[-2:]], flush=True)
        space = target
    diagonal.word.cache_clear()
    diagonal.trace.cache_clear()
    return dict(colours=n, weight=w, level=level, prime=PRIME, theorem_sha256=THEOREM_SHA256,
                cochain_sha256=sha256((data/f"su{n}-cochains.csv.gz").read_bytes()).hexdigest(), sectors=sectors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--colours", type=int, choices=(3,4), required=True)
    parser.add_argument("--weight", type=int, nargs=5, required=True)
    parser.add_argument("--colour-method", choices=("antisymmetrizer","coefficients"), default="antisymmetrizer")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = compute(args.repository.resolve(), args.data, args.colours, tuple(args.weight),args.colour_method)
    encoded = (json.dumps(result, separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError("The rank certificate differs")
