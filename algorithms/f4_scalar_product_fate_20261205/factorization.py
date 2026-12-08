"""Resolve the published middle polynomial into descendants of one scalar."""
from collections import Counter, defaultdict, deque
from fractions import Fraction
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "f4_complete_source_20261124/closed_product_rational.json"


def nonzero(values):
    return {key: v for key, v in values.items() if v}


def change(poly, i, j):
    """The flavour operation replacing j by i, contragredient on omitted slots."""
    output = Counter()
    for (omitted, gram), coefficient in poly.items():
        for pos, label in enumerate(omitted):
            if label == i:
                labels = list(omitted)
                labels[pos] = j
                output[tuple(sorted(labels)), gram] -= coefficient
        for pos, label in enumerate(gram):
            if label == j:
                labels = list(gram)
                labels[pos] = i
                output[omitted, tuple(sorted(labels))] += coefficient
    return nonzero(output)


def subtract(poly, row, factor):
    result = Counter(poly)
    for k, v in row.items():
        result[k] -= factor*v
    return nonzero(result)


def calculate():
    top = {(tuple(sorted((i, 3, 3))), (0, i)): 1 for i in range(4)}
    if any(change(top, i, i+1) for i in range(3)):
        raise ArithmeticError("The actual scalar contraction is not highest")
    pending = deque([((), top)])
    words, basis, echelon = [], [], {}
    while pending:
        word, vector = pending.popleft()
        residual, coefficients = vector, {len(words): Fraction(1)}
        for pivot, (row, expansion) in echelon.items():
            factor = residual.get(pivot, 0)
            if factor:
                residual = subtract(residual, row, factor)
                coefficients = subtract(coefficients, expansion, factor)
        if not residual:
            continue
        pivot = min(residual)
        scale = Fraction(1, residual[pivot])
        echelon[pivot] = ({k: scale*v for k, v in residual.items()},
                          {k: scale*v for k, v in coefficients.items()})
        words.append(word)
        basis.append(vector)
        for j in range(3):
            pending.append((word+(j,), change(vector, j+1, j)))
    if len(basis) != 36:
        raise ArithmeticError(("Wrong descendant dimension", len(basis)))

    actual = defaultdict(Counter)
    for term in json.loads(SOURCE.read_bytes())["terms"]:
        key = tuple(term["marked_pair"]), term["marked_bilinear_last"]
        scalar = tuple(term["omitted_flavours"]), tuple(term["scalar_bilinear"])
        actual[key][scalar] += term["coefficient"]
    marked = [Counter() for _ in basis]
    for key, vector in actual.items():
        residual = dict(vector)
        for pivot, (row, expansion) in echelon.items():
            factor = residual.get(pivot, 0)
            if factor:
                residual = subtract(residual, row, factor)
                for position, value in expansion.items():
                    marked[position][key] += factor*value
        if residual:
            raise ArithmeticError("The middle product leaves the single scalar module")
    terms = []
    reconstructed = defaultdict(Counter)
    for word, scalar, coefficients in zip(words, basis, marked):
        split = Counter()
        terms_of_mark = []
        for (pair, last), value in sorted(nonzero(coefficients).items()):
            labels = (*pair, last)
            if len(set(labels)) == 3:
                inversions = sum(a>b for k, a in enumerate(labels) for b in labels[k+1:])
                split[tuple(sorted(labels))] += (-1)**inversions * value
            terms_of_mark.append([value.numerator, value.denominator, *pair, last])
            for k, c in scalar.items():
                reconstructed[pair, last][k] += c*value
        if nonzero(split):
            raise ArithmeticError("A marked factor has a nonzero classical image")
        if terms_of_mark:
            terms.append({"lowering_word_zero_based": list(word), "marked_terms": terms_of_mark})
    if {k: nonzero(v) for k,v in reconstructed.items()} != dict(actual):
        raise ArithmeticError("Full 87-term polynomial did not reconstruct")
    return {"scalar_highest_weight": [4,3,3,1], "scalar_descendant_dimension": len(basis),
            "nonzero_descendant_coefficients": len(terms), "reconstructed_terms": sum(map(len,actual.values())),
            "all_marked_classical_residuals_zero": True, "terms": terms}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    value = calculate()
    if args.write:
        args.write.write_text(json.dumps(value, indent=2)+"\n")
    elif json.loads((HERE/"factorization.json").read_bytes()) != value:
        raise ValueError("Stored scalar-to-middle factorization changed")
    print(json.dumps({k:v for k,v in value.items() if k != "terms"}))
