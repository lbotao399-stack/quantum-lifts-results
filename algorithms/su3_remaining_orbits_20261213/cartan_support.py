"""Exact full diagonal polynomial support, before gauge invariance.

Weight (6,5,1,0,0) has one scalar jet. Every remaining letter is an odd
ghost jet. Both independent Cartan coordinates are retained. This counts
exterior-polynomial coefficients and constructs no averaging map.
"""
from collections import Counter
from hashlib import sha256
import argparse
import json
from pathlib import Path


def calculate():
    ghosts = Counter({(0, 0, 0): 1})
    for plus in range(7):
        for minus in range(6):
            if plus + minus == 0:
                continue
            for colour in range(2):
                previous = ghosts.copy()
                for (a, b, length), count in previous.items():
                    if a + plus <= 6 and b + minus <= 5:
                        ghosts[(a + plus, b + minus, length + 1)] += count
    counts = {}
    for length in range(1, 13):
        counts[length] = 2 * sum(ghosts.get((6-plus, 5-minus, length-1), 0)
                                  for plus in range(7) for minus in range(6))
    assert all(counts[length] == 0 for length in range(9, 13))
    assert counts[8] > 0
    return dict(weight_dotted_first=[6, 5, 1, 0, 0], Cartan_rank=2,
                exact_diagonal_monomial_dimensions_before_Weyl_invariance=counts,
                highest_nonzero_length=8, odd_first_jet_coordinate_count=4,
                support_argument="A length-Y monomial needs at least 2Y-13 odd first jets; five such factors vanish in four exterior coordinates.",
                implementation_sha256=sha256(Path(__file__).read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--output", type=Path)
    group.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate()
    if args.verify:
        assert json.loads(args.verify.read_bytes()) == json.loads(json.dumps(result))
    else:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["exact_diagonal_monomial_dimensions_before_Weyl_invariance"]))
