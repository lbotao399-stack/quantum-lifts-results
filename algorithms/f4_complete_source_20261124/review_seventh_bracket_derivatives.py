"""Recover the projected derivatives from finite differences and ordered-tensor Casimir moments."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat

from seventh_spectators import native_paths


def evaluate(colour, triple):
    # Ordered tensor coordinates of the antisymmetrization of the last two slots.
    signed = [(p, (-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3)))
              for p in permutations(range(3))]
    result = defaultdict(int)
    for (i, j, k), first_sign in signed:
        for (l, m, n), second_sign in signed:
            for terms in product(*(triple[q].items() for q in (i, j, k, l, m, n))):
                colours, coefficients = zip(*terms)
                a, b, c, d, e, f = colours
                factor = first_sign * second_sign * colour.metric.get((c, d), 0)
                for x in coefficients:
                    factor *= x
                if not factor:
                    continue
                for dest, x in colour.br[a][b].items():
                    result[dest, e, f] += factor*x
                    result[dest, f, e] -= factor*x
    return {k: x for k, x in result.items() if x}


def generator(colour, root, vector):
    out = defaultdict(fmpq)
    for word, x in vector.items():
        for slot, source in enumerate(word):
            for dest, y in colour.br[root][source].items():
                out[(*word[:slot], dest, *word[slot+1:])] += x*y
    return {k: x for k, x in out.items() if x}


def casimir(colour, vector):
    out = defaultdict(fmpq)
    for (i, j), metric in colour.inverse.items():
        for term, x in generator(colour, i, generator(colour, j, vector)).items():
            out[term] += metric*x
    return {k: x for k, x in out.items() if x}


def check(repository, packet):
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent/"focused_powers"))
    from colour import Colour
    from intermediate_rank import tensor_multiplicity

    colour = Colour()
    raw = packet.read_bytes()
    data = json.loads(raw)
    rows = data["types"]
    cartan, slot, direction = data["cartan"], data["varied_slot"], data["variation"]
    values = []
    for amplitude in (1, -1):
        triple = [{i: 1} for i in cartan]
        triple[slot][direction] = amplitude
        values.append(evaluate(colour, triple))
    keys = set(values[0]) | set(values[1])
    derivative = {k: fmpq(values[0].get(k, 0)-values[1].get(k, 0), 2) for k in keys}
    derivative = {k: x for k, x in derivative.items() if x}
    if {k: x for k, x in derivative.items() if k[1] < k[2]} != {tuple(k): v for k, v in data["derivative"]}:
        raise ArithmeticError("The finite difference differs from the differential")
    eigenvalues = [row["casimir"] for row in rows]
    moments = [derivative]
    for _ in eigenvalues:
        moments.append(casimir(colour, moments[-1]))
    # Invert the moment equations on all occupied ordered coordinates at once.
    keys = sorted(set().union(*moments))
    vandermonde = fmpq_mat([[v**k for v in eigenvalues] for k in range(len(rows))])
    rhs = fmpq_mat([[vector.get(term, 0) for term in keys] for vector in moments[:-1]])
    vectors = vandermonde.solve(rhs)
    last = fmpq_mat([[v**len(rows) for v in eigenvalues]])*vectors
    if last != fmpq_mat([[moments[-1].get(term, 0) for term in keys]]):
        raise ArithmeticError("An additional Casimir eigenvalue is present")
    family_rank = 0
    totals = [0, 0]
    for i, row in enumerate(rows):
        occupied = [j for j, t in enumerate(keys) if t[1] < t[2] and vectors[i, j]]
        pivot = list(keys[occupied[0]]) if occupied else None
        entry = str(vectors[i, occupied[0]]) if occupied else "0"
        if (pivot, entry, int(bool(occupied))) != (row["pivot"], row["coefficient"], row["additional_copies"]):
            raise ArithmeticError(("Incorrect projection", row["highest"]))
        if occupied:
            family_rank += row["dimension"]
        # Move the candidate scalar type to the first factor by self-duality.
        counts = [tensor_multiplicity(tuple(row["highest"]), (0, 0, 2, 1), tuple(ch["five"]))
                  for ch in data["channels"]]
        if counts != row["ghost_multiplicities"]:
            raise ArithmeticError("A ghost-channel multiplicity differs")
        for j, multiplicity in enumerate(counts):
            totals[j] += int(bool(occupied))*multiplicity
    if family_rank != data["derivative_rank"] or totals != [ch["additional"] for ch in data["channels"]]:
        raise ArithmeticError("Incorrect derivative rank or row counts")
    character_path = packet.parent/"character.json"
    inventory_path = Path(__file__).with_name("seventh_ward_complete_inventory.json")
    five = json.loads(character_path.read_bytes())
    quotient = {tuple(r["scalar_colour_dynkin_labels"]): r["remaining_scalar_copies"]
                for r in json.loads(inventory_path.read_bytes())["scalar_colour_types"]}
    exhausted = []
    for highest, n in sorted(quotient.items()):
        copies = sum(r["quotient"]*tensor_multiplicity((1, 0, 0, 0), highest, tuple(r["highest"]))
                     for r in five["scalar_irreps"] if r["quotient"])
        if n and copies == n:
            counts = [tensor_multiplicity(highest, (0, 0, 2, 1), tuple(ch["five"]))
                      for ch in five["ghost_channels"]]
            exhausted.append(dict(highest=list(highest), copies=copies, ghost_multiplicities=counts))
    if exhausted != data["marked_types_exhausted_by_unmarked_derivatives"]:
        raise ArithmeticError("Independent marked-colour tensor multiplicities differ")
    return dict(packet_sha256=sha256(raw).hexdigest(), casimir_powers=len(moments),
                ordered_coordinates=len(keys), vandermonde_determinant=str(vandermonde.det()),
                derivative_rank=family_rank, additional_rows=totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--packet", required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = check(args.repository.resolve(), args.packet)
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The independent derivative receipt differs")
    print(result["derivative_rank"], result["additional_rows"])
