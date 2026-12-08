"""Audit the complete source exclusion and the seven additional permanent classes."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path

from second_reverse_ward import ACTIVE, HERE, INPUTS, digest


def partitions(total, maximum=None):
    if not total:
        yield ()
    else:
        for first in range(min(total, maximum or total), 0, -1):
            for tail in partitions(total - first, first):
                yield (first,) + tail


def highest_weight(shape):
    even = (shape + (0, 0))[:2]
    odd = tuple(max(0, sum(row >= i for row in shape) - 2) for i in (1, 2, 3))
    return even + odd


def calculate():
    data = ACTIVE / "algorithms/su_full_jet_census_20261206/data"
    names = ("su3-degree12-restriction.json", "su3-narrow-ward.json",
             "su3-narrow-second-sources.json", "su3-one-dot-product-diagrams.json",
             "su3-bmn-sources.json", "su3-degree11-complete.json")
    restriction, first, sources, current, bmn, higher = [json.loads((data / name).read_bytes()) for name in names]
    if (restriction["kernel"] != [dict(length=9, diagram=[3, 3, 3, 3], copies=1)]
            or restriction["total_kernel_weights"] != 64
            or first["input_sha256"][names[0]] != digest(data / names[0])
            or sources["input_sha256"][names[0]] != digest(data / names[0])
            or sources["input_sha256"][names[1]] != digest(data / names[1])
            or current["full_window_permanent_lower"] != 8596746
            or any(row["diagram"][0] != 4 for row in current["wide_proper_product_lower"])
            or bmn["by_level"]["30"]["classical"] != 47806
            or bmn["by_level"]["30"]["gravitons"] + bmn["by_level"]["30"]["threshold"] != 47806
            or any(higher["vanishing_through_level"][str(order)] != 30 for order in (3, 4, 5))):
        raise ValueError("The registered target, remaining channels or current lower bound differ")
    combined = Counter()
    colours = []
    packets = {}
    for pair in ("01", "23", "45", "67"):
        path = HERE / "data" / f"colours-{pair}.json"
        record = json.loads(path.read_bytes())
        if (record["colours"] != 3 or record["maximum_input_slots"] != 7
                or record["first_colours"] != list(map(int, pair)) or record["native_input_sha256"] != INPUTS
                or record["counts"]["letter_multisets"] != 194):
            raise ValueError("Incomplete native operator symbol")
        colours.extend(record["first_colours"])
        combined.update(record["counts"])
        packets[path.name] = digest(path)
    if colours != list(range(8)):
        raise ValueError("A native input colour is missing")
    if {key: combined[key] for key in ("inputs", "equations", "nonzero_composite_coefficients")} != {
            "inputs": 90304, "equations": 1545148, "nonzero_composite_coefficients": 3470872}:
        raise ArithmeticError("The full rational symbol receipt differs")
    target = highest_weight((3, 3, 3, 3))
    required = (target[0] - 2, target[1] - 2, *(value + 2 for value in target[2:]))
    allowed = [shape for shape in partitions(14) if len(shape) < 3 or shape[2] <= 3]
    matching = [shape for shape in allowed if highest_weight(shape) == required]
    if target != (3, 3, 2, 2, 2) or required != (1, 1, 4, 4, 4) or matching:
        raise ArithmeticError("A polynomial source for the complete target module exists")
    source_by_highest = {highest_weight(shape): shape for shape in allowed}
    wide_pairs = []
    for shape in partitions(12):
        if len(shape) > 2 and shape[2] > 3:
            continue
        weight = highest_weight(shape)
        parent = (weight[0] - 2, weight[1] - 2, *(value + 2 for value in weight[2:]))
        if parent in source_by_highest:
            wide_pairs.append(dict(target_diagram=shape, source_diagram=source_by_highest[parent]))
    if len(wide_pairs) != 5:
        raise ArithmeticError("The separate wide-diagram inventory differs")
    weights = Counter()
    for mask in product((0, 1), repeat=6):
        weight = [0, 0, 4, 4, 4]
        for (dotted, flavour), occupied in zip(product(range(2), range(3)), mask):
            weight[dotted] += occupied
            weight[2 + flavour] -= occupied
        weights[tuple(weight)] += 1
    by_level = Counter()
    for weight, multiplicity in weights.items():
        if sum(weight) != 12:
            raise ArithmeticError("The forward Taylor orbit changes total degree")
        by_level[24 + sum(weight[:2])] += multiplicity
    loss = {int(level): count for level, count in first["possible_loss_by_level"].items()}
    if loss != {29: 6, 30: 1} or sum(weights.values()) != 64:
        raise ArithmeticError("The previously unresolved target multiplicities differ")
    channels = []
    for row in sources["channels"]:
        if (row["source_length"], row["target_length"]) != (10, 9):
            raise ValueError("The active-symbol degree bound is different")
        channels.append({**row, "induced_second_differential_rank": 0})
    return dict(colours=3, target_diagram=[3, 3, 3, 3], target_length=9, target_highest_weight=target,
                required_source_highest_weight=required, tested_polynomial_source_diagrams=len(allowed),
                matching_polynomial_source_diagrams=matching,
                complete_source_degrees=dict(leading_taylor_degree=14, leading_length=10,
                    maximum_three_input_slots=14-(10-3), maximum_two_input_slots=14-(10-2),
                    first_correction_taylor_degree=13, first_correction_length=9,
                    first_correction_maximum_two_input_slots=13-(9-2),
                    incoming_first_page_taylor_degree=15, incoming_first_page_length=10,
                    incoming_first_page_maximum_two_input_slots=15-(10-2)),
                all_64_target_weights=[dict(weight=w, multiplicity=m) for w, m in sorted(weights.items())],
                target_dimensions_by_level=dict(sorted(by_level.items())), channels=channels,
                separate_polynomial_degree_twelve_pairs=wide_pairs,
                inherited_all_order_inputs=dict(outgoing_closed_narrow_classes=restriction["narrow_closed"],
                    complete_derivative_free_level_30_classes=bmn["by_level"]["30"]["classical"],
                    only_third_order_source=[0, 0, 5, 5, 5], only_third_order_source_length=11,
                    maximum_dotted_target_degree=3, no_admissible_incoming_order_above=3),
                previous_unresolved_target_dimensions_by_level=loss, additional_permanent_classes=sum(loss.values()),
                previous_full_window_permanent_lower=current["full_window_permanent_lower"],
                full_window_permanent_lower=current["full_window_permanent_lower"]+sum(loss.values()),
                scope="This target module and its two incoming channels; the other degree-twelve modules remain separate.",
                score_change=0, native_symbol_packet_sha256=packets,
                inherited_input_sha256={name: digest(data / name) for name in names})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate()
    raw = (json.dumps(record, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The source-exclusion and target-count certificate differs")
    print(record["target_dimensions_by_level"], record["full_window_permanent_lower"])
