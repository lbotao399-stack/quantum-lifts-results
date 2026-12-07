"""Check the invariant partitions and their Euler indices against ordinary finite cochains."""
import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

from degree_ten_census import digest, read
from narrow_taylor_ward import highest_weight
from review_first_order_taylor_channels import finite_diagrams, rotation
from review_rotation_page_indices import highest_columns, native_cochains, permanent_characters, weights


def check(data, packet):
    result = read(packet)
    n = result["colours"]
    cutoff = {3: 30, 4: 28}[n]
    prefix = f"su{n}-"
    pins = result["input_sha256"]
    cochains = data / (prefix+"cochains.csv.gz")
    page_name, first_name = prefix+"taylor-page-indices.json", prefix+"first-order-taylor.json"
    required = {cochains.name, page_name, first_name, page_name[:-5]+"-review.json", first_name[:-5]+"-review.json"}
    if (result["cutoff"] != cutoff or set(pins) != required or
            any(digest(data / name) != value for name, value in pins.items())):
        raise ValueError("The finite character or first-order premises differ")
    pages, ward = read(data / page_name), read(data / first_name)
    if (any(read(data / (k[:-5]+"-review.json"))["packet_sha256"] != pins[k] for k in (page_name, first_name))
            or pages["input_sha256"][first_name] != pins[first_name]):
        raise ValueError("The scientific reviews use different packets")

    def get(name):
        path = data / name
        if digest(path) != pages["input_sha256"][name]:
            raise ValueError("A protected-space input changed")
        return read(path)

    ordinary = native_cochains(cochains, n, cutoff)
    highest = highest_columns(ordinary)
    complete, partial = permanent_characters(n, cutoff, get, highest, n == 4)
    permanent = {**complete, **partial}
    arrows = {(tuple(w), tuple(t)) for w, t in pages["possible_arrows"]}
    finite = finite_diagrams(highest, {sum(w) for edge in arrows for w in edge}, cutoff)
    first = {(tuple(r["source"]), tuple(r["target"])): r for r in ward["arrows"]}

    @cache
    def determinant(s):
        a, b, i, j, k = highest_weight(s)
        return a+1, b+1, i-1, j-1, k-1

    original = {tuple(sorted(map(tuple, row["weights"]))): row for row in pages["coupled_components"]}
    gain = Counter()
    pieces = incidences = 0
    for row in result["components"]:
        component = tuple(map(tuple, row["weights"]))
        prior = original.pop(component)
        j, dim = prior["level"], prior["rotation_dimension"]
        if ((row["level"], row["rotation_dimension"]) != (j, dim) or set(row["parities"]) != {"-1", "1"}
                or any(sum(weights(w).values()) != dim or 2*sum(w)+sum(w[:2]) != j for w in component)):
            raise ArithmeticError("A native rotation module changed")
        wanted = {(w, s) for w in component for s in rotation(w)}
        for p in (-1, 1):
            owner = {}
            total = Counter()
            for number, part in enumerate(row["parities"][str(p)]):
                even = odd = fixed_even = fixed_odd = 0
                if not part["nodes"]:
                    raise ValueError("Empty Taylor summand")
                for w, s in part["nodes"]:
                    w, s = tuple(w), tuple(s)
                    if (w, s) not in wanted or (w, s) in owner:
                        raise ValueError("Repeated or unknown Taylor node")
                    owner[w, s] = number
                    m = rotation(w)[s]
                    for (y, c), value in finite[s].items():
                        if c == p:
                            if (y-sum(w)) % 2:
                                odd += m*value
                            else:
                                even += m*value
                    protected = m * permanent.get(s, {}).get(p, 0)
                    if p == (-1)**sum(w):
                        fixed_even += protected
                    else:
                        fixed_odd += protected
                if even < fixed_even or odd < fixed_odd:
                    raise ArithmeticError("More protected classes than native cochains")
                lower = even+odd-2*min(even-fixed_even, odd-fixed_odd)
                counts = dict(euler=even-odd, protected_even=fixed_even, protected_odd=fixed_odd, lower=lower)
                if any(part[k] != v for k, v in counts.items()):
                    raise ArithmeticError("The independent even/odd cancellation count differs")
                total.update(counts)
                pieces += 1
            if set(owner) != wanted:
                raise ValueError("A Taylor summand is missing")
            for w, t in arrows:
                if w not in component:
                    continue
                if t not in component:
                    raise ValueError("A possible quantum differential crosses rotation components")
                if t[0]-w[0] == 1:
                    columns = first[w, t]["possible_by_length_and_parity"]
                    lengths = [y for y, c, h in columns if c == p and h]
                    if not lengths:
                        continue
                    if min(lengths) >= sum(w)+2-ward["ward_input_slots"]:
                        targets = {highest_weight(s): s for s in rotation(t) if s not in complete}
                        for s, m in rotation(w).items():
                            if s[0] <= 3 or s in complete or determinant(s) not in targets:
                                continue
                            u = targets[determinant(s)]
                            if rotation(t)[u] != m or owner[w, s] != owner[t, u]:
                                raise ArithmeticError("A possible determinant-weight map crosses the partition")
                            incidences += 1
                        continue
                if len({owner[v, s] for v in (w, t) for s in rotation(v)}) != 1:
                    raise ArithmeticError("An unrestricted differential crosses the partition")
            old = prior["parities"][str(p)]
            if any(total[k] != old[k] for k in ("euler", "protected_even", "protected_odd")):
                raise ArithmeticError("The native rotation totals differ")
            gain[j] += dim*(total["lower"]-old["lower"])
    if original:
        raise ValueError("A coupled rotation component is missing")
    levels = {j: dict(previous=r["permanent_lower"], gain=gain[int(j)], lower=r["permanent_lower"]+gain[int(j)])
              for j, r in pages["levels"].items()}
    lower = sum(v["lower"] for v in levels.values())
    if (levels != result["levels"] or result["window_lower"] != lower
            or result["previous_lower"] != pages["window_lower"]):
        raise ArithmeticError("The whole-window sum differs")
    return dict(colours=n, packet_sha256=digest(packet), finite_rows=sum(map(len, ordinary.values())),
                invariant_pieces=pieces, determinant_incidences=incidences, window_lower=lower)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--packet", type=Path, required=True)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = check(args.data, args.packet)
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The independent Taylor partition receipt differs")
    print(result, flush=True)
