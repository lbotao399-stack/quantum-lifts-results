"""Check the product quotient by signed cycles, single-trace counting and native dressing ranks."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha1
import json
from pathlib import Path

from bmn_sources import SOURCE_BLOBS, native_factors
from cochain_dimensions import colour_traces
from current_algebra import monomials
from degree_ten_census import digest, read
from exact_window_charges import known_lengths
from frontier import CUTOFFS, blocks
from orbit_level import dominant
from review_exact_window_charges import cycle_characters
from schur_characters import transpose


def check(repository, data, source, census, charges, packet, mixed=None):
    result = read(packet)
    n, cutoff = result["colours"], result["cutoff"]
    if cutoff != CUTOFFS[n] or result["derivative_free_blob"] != SOURCE_BLOBS[n]:
        raise ValueError("Wrong rank, cutoff or derivative-free table")
    special = {p.name: p for p in (charges, charges.with_name(charges.stem+"-review.json"), census)}
    if mixed is not None:
        review = mixed.with_name(mixed.stem+"-review.json")
        special.update({p.name:p for p in (mixed,review)})
    for name, pin in result["input_sha256"].items():
        if Path(name).name != name or digest(special.get(name, data/name)) != pin:
            raise ValueError(("Changed input", name))
    if not special.keys() <= result["input_sha256"].keys():
        raise ValueError("The classical inputs and their review must be pinned")
    scope = sorted(r[2:7] for r in blocks(n, cutoff) if any(r[2:7]) and r[-2:] == (0, 1))
    colour_traces(repository)
    from exact_dims import character
    characters = {}
    for q in range(1, cutoff//2+1):
        selected = sorted({dominant(w) for w in scope if sum(w) == q})
        characters.update(cycle_characters(q, selected, character))

    expected = {}
    def add(s, k):
        if s and (k < 0 or expected.setdefault(s, k) != k):
            raise ArithmeticError(("Contradictory product measurements", s, k))

    # On a one-even, one-odd face successive widths share exactly one hook.
    single = Counter()
    for (a, b, _, _), terms in monomials(n, 3*(cutoff//2)).items():
        single[a, b] += sum(len(term) == 1 for term in terms)
    for q in range(1, cutoff//2+1):
        previous = 0
        for a in range(q):
            previous = single[a, q-a] - previous
            add((a+1,) + (1,)*(q-a-1), previous)
    for layer in read(data/f"su{n}-schur8.json")["degrees"]:
        for s, row in zip(layer["diagrams"], layer["multiplicities"], strict=True):
            add(tuple(s), sum(h-p for h,p in zip(row[2::5], row[4::5], strict=True)))
    for layer in read(data/f"su{n}-dressing-characters.json")["degrees"]:
        for row in layer["diagrams"]:
            add(tuple(row["diagram"]), sum(h-p for h,p in zip(row["cohomology"], row["products"], strict=True)))

    raw = source.read_bytes()
    if sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest() != SOURCE_BLOBS[n]:
        raise ValueError("The independent derivative-free source changed")
    last_single = max(sum(w) for w, y in native_factors(repository, n))
    for col in json.loads(raw)["columns"]:
        theta = tuple(col["lam"])
        if sum(theta) > last_single and all(b["BH"] == 0 and b["grav"] == b["h"] for b in col["sectors"]):
            add(transpose(theta), 0)
    lengths, _ = known_lengths(data, n, source, census)
    for s, h in lengths.items():
        if sum(h) == 0:
            add(s, 0)
    if n == 3:
        proved = read(data/"su3-level25-complete.json")
        one = read(data/"su3-level25-cohomology.json")["one_dot"]
        if (proved["three_dot"]["products"] != proved["three_dot"]["dimension"] or
                one["products"] != one["cohomology"]):
            raise ValueError("A balanced three-colour product space falls short")
        for row in read(data/"su3-degree11-pure.json")["diagrams"]:
            add(tuple(row["diagram"]), sum(v["translated_seed"] for v in row["by_length"].values()))
        balanced = [(2,1,3,3,2), (1,0,4,4,3)]
    else:
        balanced = []
        for word in ("one", "three"):
            direct = read(data/f"su4-level23-{word}-dot-products-review.json")
            if (direct["packet_sha256"] != digest(data/f"su4-level23-{word}-dot-products.json")
                    or sum(r["products"] for r in direct["lengths"]) != sum(direct["products_lower"])):
                raise ArithmeticError("The independently evaluated determinant sum differs")
            balanced.append(tuple(direct["weight"]))
    classical = {tuple(w): h for w, h, _ in read(charges)["exact_ordinary_charges"]}
    for w in balanced:
        if n == 4:
            word = "one" if sum(w[:2]) == 1 else "three"
            if sum(read(data/f"su4-level23-{word}-dot-products-review.json")["products_lower"]) != classical[w]:
                raise ArithmeticError("The balanced determinants fail to span cohomology")
        for s in characters[w]:
            add(s, 0)
    if mixed is not None:
        measured = read(mixed)
        receipt = read(review)
        if (measured["colours"]!=n or receipt["packet_sha256"]!=digest(mixed)
                or receipt["diagrams"]!=len(measured["all_diagrams"])):
            raise ValueError("Invalid mixed-face review")
        for s,k in measured["all_diagrams"]:
            add(tuple(s),k)
    if result["diagram_codimensions"] != [[list(s), k] for s, k in sorted(expected.items())]:
        raise ArithmeticError("The independently reconstructed diagram inventory differs")

    outside = {}
    for w in scope:
        char = characters[dominant(w)]
        if char.keys() <= expected.keys():
            outside[w] = sum(m*expected[s] for s, m in char.items())
    rows, by_level = [], defaultdict(Counter)
    for w in scope:
        level = 2*sum(w)+sum(w[:2])
        counts = by_level[level]
        counts["charges"] += 1
        if w not in outside:
            continue
        k = outside[w]
        # Coefficient of (1-z_plus)(1-z_minus) in the positive-degree character.
        joint = 0
        if k:
            for i, j, sign in ((0,0,1), (1,0,-1), (0,1,-1), (1,1,1)):
                v = (w[0]-i, w[1]-j, *w[2:])
                if min(v) < 0 or not any(v):
                    continue
                if v not in outside:
                    joint = None
                    break
                joint += sign*outside[v]
        h = classical.get(w)
        counts.update(exact_product_quotients=1, quotient_dimension=k)
        if joint is not None:
            if not 0 <= joint <= k:
                raise ArithmeticError(("Invalid translated quotient", w))
            counts.update(exact_joint_quotients=1, joint_dimension=joint)
        if h is not None:
            counts.update(exact_product_ranks=1, cohomology_at_exact_ranks=h, product_rank=h-k)
        rows.append([list(w), h, k, joint])
    if (result["columns"] != ["positive_weight","classical_dimension","quotient_by_products","quotient_by_products_and_translations"]
            or rows != result["charges"] or {str(j):dict(c) for j,c in by_level.items()} != result["levels"]
            or sum(by_level.values(), Counter()) != result["total"]):
        raise ArithmeticError("The signed cycles and the ordinary charge packet disagree")
    table = {tuple(w):(h,k,joint) for w,h,k,joint in rows}
    if n == 3:
        translated = {tuple(r["weight"]):sum(r["by_length"])
                      for r in read(data/"su3-level26-translations.json")["charges"]}
        intersections = {tuple(r["weight"]):sum(r["intersection_by_length"])
                         for r in read(data/"su-translation-ward.json")["su3_level26"]}
        cross = 0
        for w in translated.keys() & table.keys():
            _, k, joint = table[w]
            if k-joint != translated[w]-intersections[w]:
                raise ArithmeticError(("Independent level-26 translation intersection differs", w))
            cross += 1
    else:
        native = read(data/"su4-level23-complete.json")["charges"]
        for w, h, p, tr, inter, joint in native:
            if table[tuple(w)] != (h,h-p,joint) or h-p-joint != tr-inter:
                raise ArithmeticError(("Independent level-23 dressing ranks differ", w))
        cross = len(native)
    return dict(colours=n, packet_sha256=digest(packet), positive_charges=len(scope),
                cycle_character_weights=len(characters), checked_diagrams=len(expected),
                native_translation_checks=cross, totals=result["total"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    for name in ("repository", "source", "census", "charges", "packet"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--mixed", type=Path, help="Include the independently reviewed mixed product faces")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = check(args.repository.resolve(), args.data, args.source, args.census, args.charges, args.packet, args.mixed)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The product-quotient verification receipt differs")
    print(result["totals"])
