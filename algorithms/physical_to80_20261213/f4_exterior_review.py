"""Native bracket identity and complete A3/A4 exterior-kernel review."""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import importlib.util
from io import StringIO
import json
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("independent_f4_character", HERE / "f4_schur333.py")
character = importlib.util.module_from_spec(spec)
with redirect_stdout(StringIO()):
    spec.loader.exec_module(character)

brackets = character.brackets
inverse = character.inverse
native = character.native
metric = {(i, j): int(value) for i, j, value in native["metric"]}


def add(output, key, value):
    output[key] = output.get(key, 0) + value


def clean(output):
    return {key: value for key, value in output.items() if value}


def pair(a, b):
    if a == b:
        return (), 0
    return ((a, b), 1) if a < b else ((b, a), -1)


# The complete adjoint Casimir, with the original inverse trace metric.
for colour in range(52):
    output = {}
    for (first, second), value in inverse.items():
        for intermediate, x in brackets[second][colour].items():
            for result, y in brackets[first][intermediate].items():
                add(output, result, value * x * y)
    assert clean(output) == {colour: 18}

# Literal two-slot identity. The metric transpose of the bracket is
# -(1/2) sum B^{ab} e_a wedge [e_b,-]. No exterior projection occurs.
literal_coefficients = 0
for first in range(52):
    for second in range(first + 1, 52):
        transpose_bracket, coupled_action = {}, {}
        for (a, b), value in inverse.items():
            for colour, coefficient in brackets[first][second].items():
                for output, action in brackets[b][colour].items():
                    word, sign = pair(a, output)
                    if sign:
                        add(transpose_bracket, word, -value * coefficient * action * sign / 2)
            for x, left in brackets[a][first].items():
                for y, right in brackets[b][second].items():
                    word, sign = pair(x, y)
                    if sign:
                        add(coupled_action, word, value * left * right * sign)
        literal_coefficients += len(set(transpose_bracket) | set(coupled_action))
        assert clean(transpose_bracket) == clean(coupled_action), (first, second)

# The native longest-Weyl involution with its prescribed minus sign is the
# bracket anti-automorphism defining the positive contravariant form.
reverse, signs = zip(*[(j, -int(value)) for j, value in native["longest_weyl"]])
for i in range(52):
    assert reverse[reverse[i]] == i and signs[i] * signs[reverse[i]] == 1
    assert character.raw_weights[reverse[i]] == tuple(-x for x in character.raw_weights[i])
    for j in range(52):
        assert metric.get((i, j), 0) == signs[i] * signs[j] * metric.get((reverse[i], reverse[j]), 0)
        assert {reverse[k]: signs[k] * value for k, value in brackets[i][j].items()} == {
            k: -signs[i] * signs[j] * value for k, value in brackets[reverse[i]][reverse[j]].items()}
        form = metric.get((i, reverse[j]), 0) * signs[j]
        assert form == metric.get((j, reverse[i]), 0) * signs[i]
        if i >= 4:
            assert form > 0 if i == j else form == 0
cartan = [[Fraction(metric.get((i, reverse[j]), 0) * signs[j]) for j in range(4)] for i in range(4)]
pivots = []
for i in range(4):
    pivot = cartan[i][i]
    assert pivot > 0
    pivots.append(str(pivot))
    for j in range(i + 1, 4):
        factor = cartan[j][i] / pivot
        cartan[j] = [x - factor * y for x, y in zip(cartan[j], cartan[i])]


def casimir(weight):
    raw = character.native_weight(weight)
    return character.inner(raw, tuple(x + 2 * y for x, y in zip(raw, character.raw_rho)))


records = []
for degree in (3, 4):
    exterior = character.exterior[degree]
    decomposition = []
    for weight in sorted(w for w in exterior if min(w) >= 0):
        shifted = character.plus(weight, character.rho)
        multiplicity = sum(sign * exterior.get(character.minus(shifted, point), 0)
                           for point, sign in character.alternant.items())
        assert multiplicity >= 0
        if multiplicity:
            eigenvalue = casimir(weight)
            assert eigenvalue.denominator == 1 and eigenvalue <= 18 * degree
            decomposition.append({"highest_weight": list(weight), "multiplicity": multiplicity,
                                  "dimension": character.dimension(weight), "casimir": int(eigenvalue)})
    assert sum(row["dimension"] * row["multiplicity"] for row in decomposition) == comb(52, degree)
    kernel = [row for row in decomposition if row["casimir"] == 18 * degree]
    assert len(kernel) == 1 and kernel[0]["multiplicity"] == 1
    assert kernel[0]["highest_weight"] == {3: [0, 0, 2, 0], 4: [0, 0, 2, 1]}[degree]
    records.append({"degree": degree, "exterior_dimension": comb(52, degree),
                    "decomposition": decomposition, "bracket_kernel": kernel,
                    "bracket_rank": comb(52, degree) - kernel[0]["dimension"]})

result = {
    "passed": True,
    "native_compressed_sha256": sha256(character.raw).hexdigest(),
    "elementary_casimir_vectors_checked": 52,
    "complete_two_slot_inputs_checked": comb(52, 2),
    "literal_two_slot_output_coefficients_checked": literal_coefficients,
    "positive_contravariant_cartan_pivots": pivots,
    "positive_contravariant_root_lines": 48,
    "anti_automorphism_pairs_checked": 52 * 52,
    "records": records,
    "proof_identity": "Positive contravariant adjoint square of the complete bracket contraction is(18r-Casimir)/2; extend the checked two-slot identity by summing over every pair of exterior slots.",
    "scope": "Complete native A3 and A4 bracket kernels and their irreducibility; no higher-differential decision.",
}
(HERE / "f4_exterior_review.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({"passed": True, "A3_dimension": records[0]["bracket_kernel"][0]["dimension"],
                  "A4_dimension": records[1]["bracket_kernel"][0]["dimension"],
                  "literal_pair_inputs": comb(52, 2)}, sort_keys=True))
