"""Bound the final formal page on the Taylor summands connected by possible differentials."""
import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from first_order_taylor_channels import partner
from polarized_cochains import polarized_column
from rotation_page_indices import permanent_diagrams
from schur_characters import partitions
from schur_census import characters


def calculate(repository, data, n):
    cutoff = {3: 30, 4: 28}[n]
    prefix = f"su{n}-"
    cochains = data / (prefix + "cochains.csv.gz")
    page_file = data / (prefix + "taylor-page-indices.json")
    first_file = data / (prefix + "first-order-taylor.json")
    pages, ward = read(page_file), read(first_file)
    pins = {path.name: digest(path) for path in (cochains, page_file, first_file)}
    for path, packet in ((page_file, pages), (first_file, ward)):
        receipt = path.with_name(path.stem + "-review.json")
        if (read(receipt)["packet_sha256"] != pins[path.name]
                or (packet["colours"], packet["cutoff"]) != (n, cutoff)
                or packet["input_sha256"][cochains.name] != pins[cochains.name]):
            raise ValueError("The finite cochains or the reviewed input packet differ")
        pins[receipt.name] = digest(receipt)
    if pages["input_sha256"][first_file.name] != pins[first_file.name]:
        raise ValueError("The rotation graph uses different first-order maps")
    full = characters(cochains, cutoff // 2)
    complete, partial, _, inputs = permanent_diagrams(repository, data, n, full, n == 4)
    if any(pages["input_sha256"].get(k) != h for k, h in inputs.items()):
        raise ValueError("The protected Taylor characters differ")
    fixed = {**complete, **partial}
    colour = colour_traces(repository)
    from exact_dims import character

    @cache
    def types(w):
        shapes = [s for s in partitions(sum(w)) if len(s) < 3 or s[2] <= 3]
        return rotation_character(w, shapes)

    @cache
    def euler(s):
        q = sum(s)
        counts = Counter()
        for y in range(q + 1):
            for p, h in polarized_column(n, s, y, colour, character).items():
                counts[p] += (-1)**((y-q) % 2) * h
        return counts

    arrows = {(tuple(a), tuple(b)) for a, b in pages["possible_arrows"]}
    first = {(tuple(r["source"]), tuple(r["target"])): r for r in ward["arrows"] if r["rank_upper"]}
    if first.keys() != {(a, b) for a, b in arrows if b[0] - a[0] == 1}:
        raise ValueError("The first-order support differs from the reviewed rotation graph")
    gains = Counter()
    results = []
    covered = set()
    for old in pages["coupled_components"]:
        weights = tuple(sorted(map(tuple, old["weights"])))
        local = [(a, b) for a, b in arrows if a in weights]
        if any(b not in weights or (a, b) in covered for a, b in local):
            raise ValueError("An arrow leaves its recorded rotation component")
        covered.update(local)
        by_parity = {}
        for p in (-1, 1):
            graph = {(w, s): set() for w in weights for s in types(w)}

            def join(nodes):
                nodes = iter(nodes)
                head = next(nodes, None)
                for node in nodes:
                    graph[head].add(node)
                    graph[node].add(head)

            for a, b in local:
                if (a, b) not in first:
                    # Higher maps may mix every Taylor type at either endpoint.
                    join((w, s) for w in (a, b) for s in types(w))
                    continue
                record = first[a, b]
                lengths = [y for y, c, h in record["possible_by_length_and_parity"] if c == p and h]
                if not lengths:
                    continue
                if any(sum(a)-y+2 > ward["ward_input_slots"] for y in lengths):
                    join((w, s) for w in (a, b) for s in types(w))
                    continue
                for src, dst, mult in record["ward_partners"]:
                    s, t = tuple(src), tuple(dst)
                    if (partner(s) != t or types(a)[s] != mult or types(b)[t] != mult):
                        raise ArithmeticError("A first-order determinant partner has different multiplicity")
                    join(((a, s), (b, t)))

            seen = set()
            pieces = []
            for root in sorted(graph):
                if root in seen:
                    continue
                todo, nodes = [root], set()
                while todo:
                    v = todo.pop()
                    if v not in nodes:
                        nodes.add(v)
                        todo.extend(graph[v] - nodes)
                seen.update(nodes)
                chi = even = odd = 0
                for w, s in nodes:
                    m = types(w)[s]
                    chi += m * euler(s)[p]
                    protected = m * fixed.get(s, (0, 0))[int(p == 1)]
                    if (-1)**sum(w) * p == 1:
                        even += protected
                    else:
                        odd += protected
                lower = even + odd + abs(chi - even + odd)
                pieces.append(dict(nodes=sorted(nodes), euler=chi, protected_even=even,
                                   protected_odd=odd, lower=lower))
            original = old["parities"][str(p)]
            if any(sum(v[k] for v in pieces) != original[k] for k in ("euler", "protected_even", "protected_odd")):
                raise ArithmeticError("The Taylor character does not reconstruct the rotation character")
            gain = sum(v["lower"] for v in pieces) - original["lower"]
            if gain < 0:
                raise ArithmeticError("Separating invariant summands lost a lower bound")
            gains[old["level"]] += old["rotation_dimension"] * gain
            by_parity[str(p)] = pieces
        results.append(dict(level=old["level"], weights=weights, rotation_dimension=old["rotation_dimension"],
                            parities=by_parity))
    if covered != arrows:
        raise ValueError("The parent components omit an allowed order")
    levels = {j: dict(previous=b["permanent_lower"], gain=gains[int(j)], lower=b["permanent_lower"]+gains[int(j)])
              for j, b in pages["levels"].items()}
    return dict(colours=n, cutoff=cutoff, input_sha256=pins, components=results, levels=levels,
                previous_lower=pages["window_lower"], window_lower=sum(v["lower"] for v in levels.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--colours", type=int, choices=(3, 4), required=True)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data, args.colours)
    raw = (json.dumps(result, separators=(",", ":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The Taylor component calculation differs")
    print(result["colours"], result["previous_lower"], result["window_lower"], flush=True)
