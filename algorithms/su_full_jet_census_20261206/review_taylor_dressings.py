"""Test the lowering action on native coefficients and reconstruct dressing ranks on native charge faces."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat

from low_levels import derivative, native
from schur_characters import branching
from review_schur_census import coefficients


def native_actions(repository):
    su = native(repository)
    from fortuity.full.letters import Q_letter, letters_up_to

    def move(l, direction, down):
        v = list(l)
        old = v[direction]
        if down and old <= 1:
            return 0, l
        v[direction] += -1 if down else 1
        return v[direction], tuple(v)

    def compose(l, first, second):
        c, m = move(l, *first)
        d, v = move(m, *second)
        return Counter({v:c*d}) if c*d else Counter()

    def split(l):
        value = Counter()
        for c, left, right in Q_letter(l):
            value[left,right] += c
        return value

    tests = Counter()
    for l in letters_up_to(10,10):
        if l[0]+l[1]+len(l[2]) > 10:
            continue
        for d in range(2):
            lower, v = move(l,d,True)
            before = Counter({k:lower*c for k,c in split(v).items()}) if lower else Counter()
            after = Counter()
            for (left,right), c in split(l).items():
                a,x = move(left,d,True)
                b,y = move(right,d,True)
                after[x,right] += a*c
                after[left,y] += b*c
            if before != after:
                raise ArithmeticError(("Quadratic coordinate change fails on the differential",l,d))
            tests["lowering_differential"] += 1
            for other in range(2):
                bracket = compose(l,(other,False),(d,True))
                bracket.subtract(compose(l,(d,True),(other,False)))
                if bracket != Counter({l:2*l[d] if other == d else 0}):
                    raise ArithmeticError(("Wrong raising/lowering commutator",l,d,other))
                tests["translation_commutators"] += 1
        # The derivative of the removed constant mode is a gauge term on a letter.
        # Check descent on invariant cyclic words with the native signed differential.
        expr = su.canonical({((l,(0,0,(0,)),(0,0,(1,))),):1})
        if expr:
            for d in range(2):
                if su.differential(derivative(su,expr,d)) != derivative(su,su.differential(expr),d):
                    raise ArithmeticError(("Translation fails on an invariant trace",l,d))
                tests["translation_differential_on_traces"] += 1
    return dict(tests)


def review(repository, data, packet):
    n = packet["colours"]
    tests = native_actions(repository)
    for name, pin in packet["input_sha256"].items():
        if sha256((data/name).read_bytes()).hexdigest() != pin:
            raise ValueError(("Input digest differs",name))
    results = []
    for layer in packet["degrees"]:
        q = layer["degree"]
        shapes, cycles = coefficients(q,repository)
        h = {tuple(r["diagram"]):r["cohomology"] for r in layer["diagrams"]}
        p = {tuple(r["diagram"]):r["products"] for r in layer["diagrams"]}
        if set(h) != set(shapes) or len(h) != len(layer["diagrams"]):
            raise ValueError("Incomplete Taylor character")
        # Match the independently reviewed native columns directly against strip tableaux.
        measurements = {}
        for name in packet["input_sha256"]:
            if not name.endswith("-span.zip"):
                continue
            with ZipFile(data/name) as z:
                manifest = json.loads(z.read("level.json"))
                for entry in manifest["representatives"]:
                    row = json.loads(z.read(entry["member"]))
                    w = tuple(row["weight"])
                    if sum(w) != q:
                        continue
                    profile = branching(w)
                    expected = {b["length"]:b["products"] for b in row["nonzero_sectors"]}
                    if any(sum(m*p[s][y] for s,m in profile.items()) != expected.get(y,0)
                           for y in range(q+1)):
                        raise ArithmeticError(("Native product minor disagrees",name,w))
                    for dot in set(permutations(w[:2])):
                        for theta in set(permutations(w[2:])):
                            measurements[dot+theta] = cycles[dot+theta]
        faces = next(r for r in json.loads((data/"one-direction-census.json").read_bytes()) if r["colours"]==n)
        for r in faces["charges"]:
            a, t = r["dotted"], r["theta"]
            if a+t != q:
                continue
            w = a,0,t,0,0
            profile = branching(w)
            for block in r["blocks"]:
                y = block["length"]
                if block["parity"] == (-1)**y and (sum(m*p[s][y] for s,m in profile.items()) != block["proper_products"]
                        or sum(m*h[s][y] for s,m in profile.items()) != len(block["finite_basis"])):
                    raise ArithmeticError(("Current-algebra trace count disagrees",w,y))
            measurements[w] = cycles[w]
        # Choose an independent set in reverse physical order using only the strip matrices.
        # The selected rows need not coincide with the signed-cycle inversion.
        order = sorted(measurements, key=lambda w:(sum(w[:2]),w), reverse=True)
        design = [[branching(w).get(s,0) for s in shapes] for w in order]
        reduced, _, rank = fmpz_mat(design).transpose().rref()
        if rank != len(shapes):
            raise ValueError("The independent rank reconstruction is underdetermined")
        select = [next(j for j in range(len(order)) if reduced[i,j]) for i in range(rank)]
        det = int(fmpz_mat([design[i] for i in select]).det())
        if not det:
            raise ArithmeticError("The independent inversion minor vanishes")
        results.append(dict(degree=q, checked_ordinary_weights=len(order), independent_rank=rank,
                            determinant=det, independent_weights=[order[i] for i in select]))
    return dict(colours=n,native_actions=tests,degrees=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--packet",type=Path,required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    raw = args.packet.read_bytes()
    result = review(args.repository.resolve(),args.data,json.loads(raw))
    result["packet_sha256"] = sha256(raw).hexdigest()
    encoded = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError("The independent review differs")
    print(result["native_actions"], [(r["degree"],r["independent_rank"],r["determinant"]) for r in result["degrees"]])
