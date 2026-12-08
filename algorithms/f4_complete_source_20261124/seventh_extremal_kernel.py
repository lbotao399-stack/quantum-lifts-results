"""Certify a full rational Ward kernel from the extremal four-ghost pair and its stabilizer."""
import argparse
from collections import defaultdict
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, fmpz_mat

from seventh_minimal_scalar import CARTAN_POWERS, MinimalPower
from seventh_spectators import native_paths


def colour_span(c):
    from colour import items, wedge

    high, low = c.high[4][0], c.low[4, 0]
    if any(x+y for x, y in zip(c.weight(high), c.weight(low), strict=True)):
        raise ArithmeticError("The extremal tensor has nonzero Cartan weight")
    longest = c.data["longest_weyl"]
    for src, dest in ((high, low), (low, high)):
        if wedge([longest[i][0] for i in items(src)])[0] != dest:
            raise ArithmeticError("The native longest element does not exchange the extremal lines")
    roots = [s for s in range(4, 52) if not c.act(s, high) and not c.act(s, low)]
    # Rows act on the right. Row i is the image of native colour i.
    matrices = [fmpq_mat([[c.br[s][i].get(j, 0) for j in range(52)] for i in range(52)])
                for s in [*range(4), *roots]]
    matrices.append(fmpq_mat([[fmpq(sign) if j == dst else 0 for j in range(52)]
                              for dst, sign in longest]))
    colours = [26, 27, 21, 12, 18, 24, 17, 23, 14, 16, 0, 1]
    basis = fmpq_mat([[int(i == j) for j in range(52)] for i in colours])
    ranks = [basis.rank()]
    while ranks[-1] < 52:
        rows = basis.tolist()
        for matrix in matrices:
            rows.extend((basis * matrix).tolist())
        reduced, rank = fmpq_mat(rows).rref()
        if rank == ranks[-1]:
            raise ArithmeticError("The recorded external colours fail to generate the adjoint")
        basis = fmpq_mat(reduced.tolist()[:rank])
        ranks.append(rank)
    return {"root_stabilizer": roots, "colours": colours, "rational_span_dimensions": ranks}


def certified_kernel(packet, minor):
    raw = packet.read_bytes()
    data = json.loads(gzip.decompress(raw) if packet.suffix == ".gz" else raw)
    checked = json.loads(minor.read_bytes())
    if checked.get("packet_sha256") != sha256(raw).hexdigest():
        raise ValueError("The lower-rank receipt belongs to a different packet")
    group, = data["types"]
    lower, = checked["types"]
    vectors = group["rational_kernel"]
    size = len(data["columns"])
    if (lower["weight"] != group["weight"] or lower["rank_lower"] != group["rank"]
            or checked["seed_columns"] != size or sum(v["rank"] for v in checked["verified_seed_spaces"]) != size
            or not lower["determinant_mod_prime"] or len(vectors) != group["free"]):
        raise ArithmeticError("The native seed spaces or the independent rank lower bound differ")
    kernel = fmpz_mat(vectors)
    if (kernel.ncols() != size or kernel.rank() != len(vectors)
            or lower["rank_lower"] + len(vectors) != size
            or not (fmpz_mat([row[-1] for row in data["rows"]]) * kernel.transpose()).is_zero()):
        raise ArithmeticError("The proposed rational vectors do not exhaust the selected minor kernel")
    return data, vectors, checked


def native_descent(c, harmonic, power, columns, vector):
    from colour import add
    from first_page_tower import Mixed

    class Descent(Mixed):
        def __init__(self):
            self.c, self.H, self.n = c, harmonic, 5
            self.high_weight = {5: [c.weight(word) for word in harmonic.high[5]]}
            self.low_weight = {5: [c.weight(harmonic.low[5, j]) for j in range(2)]}
            self.vectors = {(i, j): defaultdict(fmpq) for i in range(2) for j in range(2)}

        def add_action(self, out, root, vector, factor):
            for word, x in vector.items():
                for dest, y in power.act(root, word).items():
                    add(out, dest, factor*x*y)

    model = Descent()
    for coeff, column in zip(vector, columns, strict=True):
        if not coeff:
            continue
        i, j = column["ghosts"]
        phase = harmonic.phase[5, j] / harmonic.phase[5, i]
        for *indices, value in column["seed"]:
            word = tuple(indices)
            model.vectors[i, j][word] += coeff * value
            if i != j:
                target, sign = power.reverse(word)
                model.vectors[j, i][target] += coeff * value * phase * sign
    model.vectors = {ij: {k: x for k, x in v.items() if x} for ij, v in model.vectors.items()}
    return model


def verify(repository, minimal, packet, minor, all_colours=False):
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent / "eight_albert_review"))
    from colour import Colour
    from first_page_tower import Harmonics

    data, vectors, checked = certified_kernel(packet, minor)
    c = Colour()
    harmonic = Harmonics(c)
    power = MinimalPower(minimal, c, CARTAN_POWERS[data["scalar"]])
    span = colour_span(c)
    colours = list(range(52)) if all_colours else span["colours"]
    sizes = [len(power.words(weight)) for weight in c.weights]
    direct = []
    for index, vector in enumerate(vectors):
        model = native_descent(c, harmonic, power, data["columns"], vector)
        for r in colours:
            if model.test(0, 0, r):
                raise ArithmeticError(f"Nonzero rational Ward polynomial on external colour {r}")
            model.upper_vector.cache_clear()
        model.lower_vector.cache_clear()
        if all_colours:
            direct.append(dict(vector=index, colours=len(colours), coordinates=sum(sizes), nonzero=0))
    if all_colours:
        return direct
    return dict(packet_sha256=checked["packet_sha256"], minor_sha256=sha256(minor.read_bytes()).hexdigest(),
                scalar=data["scalar"], columns=len(data["columns"]), rational_rank=checked["types"][0]["rank_lower"], nullity=len(vectors),
                external_span=span, tested_coordinates_per_vector=sum(sizes[r] for r in span["colours"]),
                all_coordinates_per_vector=sum(sizes), nonzero_rational_residuals=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repository", "minimal", "packet", "minor"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--all-colours", action="store_true",
                        help="Substitute each kernel vector on all 52 external colours directly")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = verify(args.repository.resolve(), args.minimal, args.packet, args.minor, args.all_colours)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The rational kernel certificate differs")
    if args.all_colours:
        print(sum(row["coordinates"] for row in result), "rational residuals checked")
    else:
        print(result["rational_rank"], result["nullity"], result["external_span"]["rational_span_dimensions"])
