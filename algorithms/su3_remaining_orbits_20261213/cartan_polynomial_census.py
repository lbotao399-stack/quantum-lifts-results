"""Exact full Weyl-invariant Cartan polynomial character at mixed degree twelve.

The SU3 Cartan is the two-dimensional standard representation of its Weyl
permutation group. Its three conjugacy classes have sizes 1,3,2; traces
2,0,-1; and determinants 1,-1,1. No native cochain or relation is removed.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

PACKAGE = Path(__file__).resolve().parent


def ghost_coefficients(trace, determinant):
    # For one odd ghost jet the exterior character is 1 + trace*u + det*u^2.
    result = Counter({(0, 0, 0): 1})
    for plus in range(8):
        for minus in range(6):
            if plus + minus == 0:
                continue
            previous = result
            result = Counter()
            for (a, b, count), coefficient in previous.items():
                for occupied, factor in ((0,1), (1,trace), (2,determinant)):
                    if a+occupied*plus <= 7 and b+occupied*minus <= 5 and count+occupied <= 11:
                        result[(a+occupied*plus,b+occupied*minus,count+occupied)] += coefficient*factor
            result = Counter({key:value for key,value in result.items() if value})
    return result


def calculate():
    registration_path = PACKAGE / "cartan_polynomial_registration.json"
    registration = json.loads(registration_path.read_bytes())
    assert sha256(Path(__file__).read_bytes()).hexdigest() == registration["implementation_sha256"]
    contributions = []
    for size, trace, determinant in registration["Weyl_conjugacy_classes_size_trace_determinant"]:
        coefficients = ghost_coefficients(trace, determinant)
        rows = []
        for length in range(1,13):
            ordinary = {}
            for a,b in ((6,5),(7,4)):
                # Exactly one scalar jet transforms in the same Cartan standard
                # representation; its dotted jet can have every allowed degree.
                ordinary[f"{a},{b}"] = trace*sum(coefficients.get((a-r,b-s,length-1),0)
                                                for r in range(a+1) for s in range(b+1))
            rows.append(dict(length=length, ordinary_character=ordinary,
                             dotted_highest_character=ordinary["6,5"]-ordinary["7,4"]))
        contributions.append(dict(class_size=size, standard_trace=trace,
                                  standard_determinant=determinant, rows=rows))
    rows = []
    for length in range(1,13):
        ordinary = {}
        for charge in ("6,5","7,4"):
            numerator = sum(item["class_size"]*item["rows"][length-1]["ordinary_character"][charge]
                            for item in contributions)
            quotient, remainder = divmod(numerator,6)
            assert remainder == 0 and quotient >= 0
            ordinary[charge] = quotient
        highest = ordinary["6,5"]-ordinary["7,4"]
        assert highest >= 0
        rows.append(dict(length=length, complete_Weyl_invariant_ordinary_dimensions=ordinary,
                         complete_Weyl_invariant_dotted_highest_dimension=highest))
    return dict(schema="su3-complete-Cartan-polynomial-character-v1", weight=[6,5,1,0,0],
                registration_sha256=sha256(registration_path.read_bytes()).hexdigest(),
                Weyl_classes=contributions, lengths=rows,
                scope="Complete diagonal polynomial target only; a restriction-rank upper bound, not a classical-kernel upper bound.",
                score_change=0)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--output",type=Path)
    group.add_argument("--verify",type=Path)
    args=parser.parse_args(); result=calculate()
    if args.verify:
        assert result == json.loads(args.verify.read_bytes())
    else:
        args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({row["length"]:row["complete_Weyl_invariant_dotted_highest_dimension"] for row in result["lengths"]}))
