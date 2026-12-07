"""Combine the two finite-rank minor replays with the registered primitive and stable tail."""
import argparse
import json
from pathlib import Path

from degree_ten_census import digest, read


def classify(data):
    registration = data / "nine-letter-rank-registration.json"
    plan = read(registration)
    if (plan["gate"] != "L-B09" or plan["group"] != "SU(N), N >= 2"
            or plan["ordinary_dotted_highest_weight"] != [6, 6, 0, 0, 0]
            or plan["taylor_diagram"] != [6, 6] or plan["length"] != 9
            or plan["conjugation_parity"] != -1):
        raise ValueError("The registered sector has changed")
    length = plan["length"]
    family_path = data / "su4-pure-family.json"
    family = read(family_path)
    if family["diagram"] != plan["taylor_diagram"] or any(
            digest(data / name) != pin for name, pin in family["inputs_sha256"].items()):
        raise ValueError("The primitive's discovery inputs differ")
    primitive = read(data / "su4-pure-rational-cycle-review.json")
    stable = read(data / "su4-pure-stable.json")
    if (primitive["length"] != length or primitive["weight"] != plan["ordinary_dotted_highest_weight"]
            or not primitive["highest_weight"] or primitive["diagonal_coefficients"] <= 0
            or any(row[2] for row in primitive["proper_negative"])
            or max(primitive["translation_parent_degrees"]) >= primitive["minimum_cartan_degree"]
            or stable["weight"] != plan["taylor_diagram"] or any(stable["stable_negative_by_length"])):
        raise ArithmeticError("The primitive or stable lower bound fails")

    names = ("nine-letter-rank-minors.json", "nine-letter-rank-review.json")
    main, review = (read(data / name) for name in names)
    if (main["dimensions"] != review["dimensions"]
            or set(main["dimensions"]) != {"0", "3", "4", "5", "6", "7"}):
        raise ArithmeticError("The two cochain counts differ")
    counts = main["dimensions"]
    stable_ranks = []
    previous = 0
    for dimension in counts["0"]:
        previous = dimension - previous
        if previous < 0:
            raise ArithmeticError("Inconsistent acyclic dimensions")
        stable_ranks.append(previous)

    colours = {}
    for n in range(3, 8):
        key = str(n)
        ranks = []
        for block, prime in ((main, 1000003), (review, 1000033)):
            if block["registration_sha256"] != digest(registration) or block["prime"] != prime:
                raise ValueError("The specialization belongs to a different trial")
            pair = []
            for source in (length - 1, length):
                record = block["maps"][str(source)]
                minor = record["colours"][key]
                rank = minor["rank"]
                if (record["stable_rank"] != stable_ranks[source]
                        or len(set(record["trials"])) != record["stable_rank"]
                        or len(minor["rows"]) != rank or len(minor["columns"]) != rank
                        or len(set(minor["columns"])) != rank
                        or len({(i, tuple(row)) for i, row in minor["rows"]}) != rank
                        or not 0 < minor["determinant"] < prime
                        or not all(0 <= col < record["stable_rank"] for col in minor["columns"])):
                    raise ArithmeticError(("Invalid replayed minor", n, source, prime))
                pair.append(rank)
            ranks.append(pair)
        if ranks[0] != ranks[1]:
            raise ArithmeticError(("Independent finite-rank lower bounds differ", n))
        cochains = counts[key][length - 1:length + 2]
        upper = cochains[1] - sum(ranks[0])
        lower = int(n == 4)  # The rational primitive supplies this lower bound.
        if upper != lower:
            raise ArithmeticError(("The two bounds on cohomology do not meet", n, lower, upper))
        colours[key] = dict(dimensions=cochains, ranks=ranks[0], cohomology=upper, primitive=lower)

    predictions = plan["held_out_predictions"]
    if [row["colours"] for row in predictions] != [5, 6, 7] or any(
        colours[str(row["colours"])]["cohomology"] != row["negative_middle_cohomology"]
        for row in predictions
    ):
        raise ArithmeticError("A registered held-out prediction differs")
    tail = counts["0"][length - 1:length + 2]
    if colours["7"]["dimensions"] != tail or colours["7"]["ranks"] != stable_ranks[length - 1:length + 1]:
        raise ArithmeticError("The three adjacent spaces have not stabilized")
    return dict(registration_sha256=digest(registration), primitive_family_sha256=digest(family_path),
                minors_sha256={name: digest(data / name) for name in names},
                diagram=plan["taylor_diagram"], length=length, conjugation_parity=-1,
                two_colour_negative_dimension=0, colours=colours,
                stable_from_colours=7, stable_dimensions=tail, stable_cohomology=0,
                held_out_predictions=predictions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    report = classify(args.data)
    raw = (json.dumps(report, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The rank classification differs")
    print({n: row["cohomology"] for n, row in report["colours"].items()})
