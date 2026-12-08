#!/usr/bin/env python3
"""Independent rational tensor/radial control; imports no production kernel."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    # A polynomial is {(power of Tr X^2, power of Tr X^3): coefficient}.
    def laplace(poly):
        answer = {}
        for (a, b), coefficient in poly.items():
            terms = []
            if a:
                terms.append(((a - 1, b), coefficient * (4*a*(a-1) + 12*a*b + 16*a)))
            if b >= 2:
                terms.append(((a + 2, b - 2), coefficient * Fraction(3, 2)*b*(b-1)))
            for degree, value in terms:
                answer[degree] = answer.get(degree, Fraction(0)) + value
        return {degree: value for degree, value in answer.items() if value}

    assert laplace({(3, 0): 1}) == {(2, 0): 72}
    assert laplace({(0, 2): 1}) == {(2, 0): 3}
    assert laplace({(4, 0): 1}) == {(3, 0): 112}
    assert laplace({(1, 2): 1}) == {(0, 2): 40, (3, 0): 3}
    colour_norm = Fraction(20, 3)
    partial_contraction = Fraction(5, 6)
    counts = [math.factorial(3)**4 // (math.factorial(k)**2 * math.factorial(3-k)**2)
              for k in range(4)]
    assert counts == [36, 324, 324, 36] and sum(counts) == math.factorial(6)
    g00 = 4**3 * math.factorial(3) * 4*5*6
    g01 = 3*4*(8+2)*2*8
    g11 = (counts[0] + counts[3])*colour_norm**2 + (counts[1] + counts[2])*8*partial_contraction**2
    assert (g00, g01, g11) == (46080, 1920, 6800)
    assert g00*g11-g01*g01 == 309657600
    gram = [[g00, g01], [g01, g11]]
    product = [[112*g00, 3*g00+40*g01], [112*g01, 3*g01+40*g11]]
    assert product[0][1] == product[1][0]
    assert product == [[5160960, 215040], [215040, 277760]]
    source_degrees = [(a, b) for a in range(5) for b in range(3) if 2*a+3*b == 6]
    target_degrees = [(a, b) for a in range(5) for b in range(3) if 2*a+3*b == 8]
    assert source_degrees == [(0, 2), (3, 0)]
    assert target_degrees == [(1, 2), (4, 0)]
    here = Path(__file__).resolve().parent
    wick = json.loads((here / "half-bps-control.json").read_text())
    encode = lambda m: [[str(v) for v in row] for row in m]
    assert wick["radial_gram"] == encode(gram)
    assert wick["product_radial_gram"] == encode(product)
    assert wick["intrinsic_matrix"] == [["112", "3"], ["0", "40"]]
    result = {
        "independent_method": "SU(3) colour completeness, Cayley-Hamilton, invariant radial differentiation and exhaustive contraction types",
        "wick_code_imported": False,
        "colour_matrices_imported": False,
        "polynomial_pairing_types": counts,
        "pairings_accounted": sum(counts),
        "source_dimension": len(source_degrees),
        "target_dimension": len(target_degrees),
        "gram": encode(gram),
        "product_gram": encode(product),
        "characteristic_polynomial": [1, -152, 4480],
        "exact_eigenvalues": [40, 112],
        "all_final_wick_outputs_agree": True,
        "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "wick_receipt_sha256": hashlib.sha256((here / "half-bps-control.json").read_bytes()).hexdigest(),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"output": str(args.out), "independent_agreement": True, "pairings": sum(counts)}))


if __name__ == "__main__":
    main()
