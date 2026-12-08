"""Recover complete rational product and translation characters from reviewed charge ranks."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq_mat, fmpz_mat

from cartan_taylor import tested_axes
from degree_ten_census import digest, read
from orbit_level import PERMUTATIONS, dominant, rename_weight
from review_schur_census import coefficients
from schur_characters import branching


def dressing_weights(data, n, q, table, rectangle, pins):
    ranks, translations, intersections = {}, {}, {}
    for level in range(max(19, 2*q), 26 if n == 3 else 23):
        face = {24: "-dotted", 25: "-five-dot" if q == 10 else "-seven-dot"}.get(level, "")
        stem = f"su{n}-level{level}{face}-span"
        packet, receipt = stem+".zip", stem+"-review.json"
        pins.update({k: digest(data/k) for k in (packet, receipt)})
        review = read(data/receipt)
        seen = set()
        with ZipFile(data/packet) as archive:
            scope = json.loads(archive.read("level.json"))
            if (review["archive_sha256"] != pins[packet] or scope["dimensions"] != review["dimensions"]
                    or any((v["level"], v["colours"]) != (level, n) for v in (scope,review))
                    or scope["inputs"]["character_sha256"] != pins[f"su{n}-cochains.csv.gz"]):
                raise ValueError("The dressing packet does not match the independent rank receipt")
            for member in scope["representatives"]:
                row = json.loads(archive.read(member["member"]))
                w = tuple(row["weight"])
                if sum(w) != q:
                    continue
                orbit = {rename_weight(w, *p) for p in PERMUTATIONS}
                if (orbit != set(map(tuple, member["orbit"])) or seen & orbit
                        or sum(w[:2]) != level-2*q or row["inputs"] != scope["inputs"]):
                    raise ValueError("Wrong dressing charge orbit")
                seen.update(orbit)
                h, products, translated, joint = ([0]*(q+1) for _ in range(4))
                for block in row["nonzero_sectors"]:
                    y = block["length"]
                    if h[y] or block["parity"] != (-1)**y or not 0 <= block["products"] <= block["dimension"]:
                        raise ArithmeticError("Invalid product rank or conjugation parity")
                    h[y], products[y] = block["dimension"], block["products"]
                    translated[y], joint[y] = block["translations"], block["intersection"]
                missing = branching(w).get(tuple(rectangle["diagram"]), 0) if rectangle else 0
                if row.get("unreached_signed_index", [0, 0]) != [missing, 0]:
                    raise ArithmeticError("A dressing deficit is missing its separated representative")
                if missing:
                    h[rectangle["length"]] += missing
                for v in orbit:
                    ranks[v], translations[v], intersections[v] = h + products, translated, joint
        if seen != {w for w in table if sum(w[:2]) == level-2*q}:
            raise ValueError("The sampled physical level omits an ordinary charge")
    return ranks, translations, intersections


def invert(ranks, faces, shapes, table, q):
    for row in faces["charges"]:
        a, t = row["dotted"], row["theta"]
        if a+t != q:
            continue
        h, products = [0]*(q+1), [0]*(q+1)
        for block in row["blocks"]:
            y, terms = block["length"], block["finite_basis"]
            if terms:
                if h[y] or block["proper_products"] != sum(len(term) >= 2 for term in terms):
                    raise ArithmeticError("A one-direction product count differs")
                h[y], products[y] = len(terms), block["proper_products"]
        w = a,0,t,0,0
        if w in ranks and ranks[w] != h + products:
            raise ArithmeticError("The native dressing and current-algebra ranks disagree")
        ranks[w] = h + products

    candidates = sorted(w for w in ranks if w == dominant(w))
    echelon, _, rank = fmpz_mat([table[w] for w in candidates]).transpose().rref()
    if rank != len(shapes):
        raise ArithmeticError("The observed charges do not determine all Taylor diagrams")
    selected = [candidates[next(j for j in range(len(candidates)) if echelon[i,j])] for i in range(rank)]
    matrix = fmpz_mat([table[w] for w in selected])
    solution = fmpq_mat(matrix).solve(fmpq_mat([ranks[w] for w in selected]))
    if any(v.q != 1 or v < 0 for row in solution.tolist() for v in row):
        raise ArithmeticError("The inferred multilinear multiplicities are not nonnegative integers")
    values = fmpz_mat([[int(v) for v in row] for row in solution.tolist()])
    if fmpz_mat([table[w] for w in ranks])*values != fmpz_mat(list(ranks.values())):
        raise ArithmeticError("A measured rank differs outside the inversion basis")
    return selected, int(matrix.det()), values.tolist()


def low_characters(factors):
    by_degree = {}
    for layer in factors["degrees"]:
        q = layer["degree"]
        if q not in (7,8):
            continue
        result = {}
        for s, values in zip(layer["diagrams"], layer["multiplicities"], strict=True):
            lengths = [0]*(q+1)
            for i,(y,p) in enumerate(layer["coordinates"]):
                h, stable = values[5*i+2:5*i+4]
                if h != stable or (h and p != (-1)**y):
                    raise ArithmeticError("A needed parent lacks its stable lift or Cartan parity")
                lengths[y] += h
            result[tuple(s)] = lengths
        by_degree[q] = result
    return by_degree


def predecessor(known, w, steps, length):
    charge = (w[0]-steps[0], w[1]-steps[1], *w[2:])
    degree = sum(charge)
    if min(charge) < 0 or length > degree:
        return 0
    return sum(m * known[degree][s][length] for s,m in branching(charge).items())


def layer(repository, data, n, q, proof, faces, rectangle, known, pins):
    shapes, table = coefficients(q, repository)
    ranks, measured_translations, measured_intersections = dressing_weights(data, n, q, table, rectangle, pins)
    selected, det, values = invert(ranks, faces, shapes, table, q)
    signed = {tuple(r["diagram"]): (r["negative_parity"], r["positive_parity"])
              for r in proof["detected"]}
    if set(shapes) != set(signed) or len(table) != comb(q+4,4):
        raise ValueError("The Cartan-injective degree is incomplete")
    diagrams, quotient, proper = [], {}, {}
    known[q] = {}
    for shape, row in zip(shapes, values, strict=True):
        h, products = list(map(int,row[:q+1])), list(map(int,row[q+1:]))
        difference = [x-y for x,y in zip(h,products, strict=True)]
        if min(difference) < 0 or (sum(h[1::2]), sum(h[::2])) != signed[shape]:
            raise ArithmeticError("The product image or Cartan parity character disagrees")
        diagrams.append(dict(diagram=shape, cohomology=h, products=products))
        known[q][shape], proper[shape] = h, products
        if any(difference):
            quotient[shape] = {y:v for y,v in enumerate(difference) if v}
    expected = {(q-y+1,) + (1,)*(y-1): {y:1} for y in range(2,n+1)}
    if rectangle:
        expected[tuple(rectangle["diagram"])] = {rectangle["length"]:1}
    if quotient != expected:
        raise ArithmeticError(("Additional indecomposables require their own translation and stable tests", quotient))
    # A single-graviton trace has y differentiated factors and at most three exterior Taylor slots.
    if any(q-y-3 <= 0 for y in range(2,n+1)):
        raise ValueError("An undifferentiated single-graviton coefficient could remain")

    levels, digest_rows = {}, sha256()
    direct_checks = 0
    for w in sorted(table):
        strips = branching(w)
        if table[w] != [strips.get(s, 0) for s in shapes]:
            raise ArithmeticError("Strip tableaux and signed permutation cycles differ")
        j = 2*q + sum(w[:2])
        counts = levels.setdefault(j, Counter())
        counts["charges"] += 1
        for y in range(q+1):
            h = sum(m*known[q][s][y] for s,m in strips.items())
            products = sum(m*proper[s][y] for s,m in strips.items())
            primitive = strips.get(tuple(rectangle["diagram"]),0) if rectangle and y == rectangle["length"] else 0
            if w[:2] == (1,1):
                translations = measured_translations[w][y]
            else:
                translations = (predecessor(known,w,(1,0),y) + predecessor(known,w,(0,1),y)
                                - predecessor(known,w,(1,1),y))
            intersection = products + translations - (h-primitive)
            if not 0 <= intersection <= min(products,translations) <= h:
                raise ArithmeticError(("Inconsistent rational dressing ranks", w, y))
            if w in measured_translations:
                if (translations,intersection) != (measured_translations[w][y], measured_intersections[w][y]):
                    raise ArithmeticError(("Direct trace minors disagree with the translation calculation", w, y))
                direct_checks += 1
            digest_rows.update((json.dumps([*w,y,h,products,translations,intersection,primitive],
                                           separators=(",",":"))+"\n").encode())
            counts.update(permanent=h, products=products, translations=translations, intersection=intersection,
                          joint_quotient=primitive, stable_image=h-primitive)
    for j,row in levels.items():
        previous = proof["by_level"][str(j)]
        if (row["charges"] != (j-2*q+1)*comb(3*q-j+2,2)
                or row["permanent"] != previous["negative_parity"] + previous["positive_parity"]
                or rectangle and row["joint_quotient"] != rectangle["diagram_dimensions_by_level"].get(str(j),0)):
            raise ArithmeticError("The full charge, Cartan or primitive character differs")
    return dict(degree=q, ordinary_charges=len(table), measured_charges=len(ranks),
                checked_translation_and_intersection_blocks=direct_checks,
                inversion_weights=selected, character_determinant=det, diagrams=diagrams,
                outside_products=[dict(diagram=s, lengths=v) for s,v in quotient.items()],
                charge_length_sha256=digest_rows.hexdigest(), by_level=dict(sorted(levels.items())))


def calculate(repository, data, n):
    names = [f"su{n}-schur-survivors.json", "one-direction-census.json", "one-direction-review.json",
             f"su{n}-schur8.json", f"su{n}-schur8-cartan.json", f"su{n}-cochains.csv.gz"]
    if n == 3:
        names.extend(("su3-degree10-census.json", "su3-pure-dotted-primitive.json",
                      "su3-pure-dotted-primitive-review.json", "su3-level24-dressings.json",
                      "su3-level25-five-seven-dressings.json"))
    pins = {name:digest(data/name) for name in names}
    nine = next(r for r in read(data/names[0])["degrees"] if r["degree"] == 9)
    faces, axes_review = [next(r for r in read(data/k) if r["colours"] == n) for k in names[1:3]]
    tested_axes(faces, axes_review)
    factors, cartan = (read(data/k) for k in names[3:5])
    if (factors["maximum"] != 8 or cartan["taylor_degree_through"] != 8
            or cartan["input_sha256"][names[3]] != pins[names[3]]
            or any(x[i+2] != x[i+3] for r in factors["degrees"] for x in r["multiplicities"]
                   for i in range(0,len(x),5))):
        raise ValueError("A nonzero proper factor through degree eight lacks its stable or Cartan witness")
    known = low_characters(factors)
    results = [layer(repository,data,n,9,nine,faces,None,known,pins)]
    if n == 3:
        ten, rectangle, independent = (read(data/k) for k in names[6:9])
        if (rectangle["diagram"] != [5,5] or rectangle["length"] != 7 or rectangle["parity"] != -1
                or independent["certificate_sha256"] != pins[names[7]] or independent["stable_cohomology"]
                or ten["degree_ten"]["degree"] != 10):
            raise ValueError("The separated rectangular class differs")
        results.append(layer(repository,data,n,10,ten["degree_ten"],faces,rectangle,known,pins))
    return dict(colours=n, input_sha256=pins, degrees=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--colours", type=int, choices=(3,4), required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(), args.data, args.colours)
    encoded = (json.dumps(record, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError("The rational dressing characters differ")
    for r in record["degrees"]:
        print(r["degree"], r["ordinary_charges"], r["character_determinant"], r["outside_products"])
