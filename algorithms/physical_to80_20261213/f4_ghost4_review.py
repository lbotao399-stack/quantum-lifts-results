"""Independent exact tuple-wedge review of every four-ghost kernel seed.

This checker does not import the production C++ mask arithmetic, elimination,
recurrence implementation, or rational reconstruction. It verifies exported
rational columns in literal native equations. The modular upper dimensions
remain the production rank calculation, authenticated here by its complete
outputs; the rational columns give independent lower dimensions.
"""

import argparse
import base64
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from time import process_time


ROOT = Path(__file__).resolve().parents[2]
LOWEST3 = (11, 12, 42)
LOWEST4 = (11, 12, 18, 42)
FIRST_LABEL = (0, 0, 2, 1)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def prime(value):
    return value >= 2 and all(value % p for p in range(2, isqrt(value) + 1))


def sorted_wedge(word):
    if len(set(word)) != len(word):
        return (), 0
    sign = -1 if sum(word[i] > word[j] for i in range(len(word))
                    for j in range(i + 1, len(word))) % 2 else 1
    return tuple(sorted(word)), sign


def mask_word(mask):
    assert 0 <= mask < 1 << 52
    return tuple(i for i in range(52) if (mask >> i) & 1)


def add(target, word, value):
    if value:
        target[word] = target.get(word, 0) + value


def clean(polynomial):
    return {word: value for word, value in polynomial.items() if value}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).with_name("f4_ghost4_review.json"))
    args = parser.parse_args()
    started = process_time()
    candidate = json.loads(args.input.read_text())
    assert candidate["all_rational_reconstructions_succeeded"]
    assert not candidate["unreconstructed"]
    assert all(prime(p) for p in candidate["primes"])
    for path, expected in candidate["modular_input_sha256"].items():
        assert digest(args.input.parent / path) == expected, path

    character_path = Path(__file__).with_name("f4_schur333.json")
    character = json.loads(character_path.read_text())
    assert character["passed"]
    expected_types = {tuple(row["highest_weight"]): row["multiplicity"]
                      for row in character["decomposition"]}
    assert len(expected_types) == 190 and sum(expected_types.values()) == 16151
    records = candidate["records"]
    assert len(records) == 190
    assert {tuple(r["weight"]): r["scalar_copies"] for r in records} == expected_types

    # Decode the native table independently. The compressed bytes are the
    # immutable public input, shared with the production calculation.
    native_path = ROOT / "algorithms/f4_seventh_extension_20261212/native.b64"
    raw = base64.b64decode(native_path.read_bytes())
    assert sha256(raw).hexdigest() == "2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b"
    native = json.loads(gzip.decompress(raw))
    brackets = [[{} for _ in range(52)] for _ in range(52)]
    for i, j, values in native["brackets"]:
        brackets[i][j] = dict(values)
        brackets[j][i] = {k: -v for k, v in values}
    inverse = {(i, j): Fraction(value) for i, j, value in native["inverse"]}
    raw_weights = [tuple(brackets[h][i].get(i, 0) for h in range(4))
                   for i in range(52)]
    root_index = {weight: i for i, weight in enumerate(raw_weights) if i >= 4}
    positive = [i for i in range(4, 52) if raw_weights[i] > (0, 0, 0, 0)]
    assert len(positive) == 24
    opposite = {i: root_index[tuple(-x for x in raw_weights[i])] for i in positive}
    twice_rho = tuple(sum(raw_weights[i][j] for i in positive) for j in range(4))
    coroots = []
    for e, f in zip(native["raising"], native["lowering"]):
        h = brackets[e][f]
        denominator = sum(value * raw_weights[e][j] for j, value in h.items())
        coroots.append(tuple(Fraction(2 * h.get(j, 0), denominator) for j in range(4)))

    @cache
    def raw_weight(word):
        return tuple(sum(raw_weights[i][j] for i in word) for j in range(4))

    @cache
    def dynkin_weight(word):
        raw_value = raw_weight(word)
        labels = tuple(sum(x * y for x, y in zip(raw_value, coroot)) for coroot in coroots)
        assert all(label.denominator == 1 for label in labels)
        return tuple(map(int, labels))

    def inner(a, b):
        return sum(x * y * inverse.get((i, j), 0)
                   for i, x in enumerate(a) for j, y in enumerate(b))

    @cache
    def single_action(root, word):
        output = Counter()
        for position, value in enumerate(word):
            for replacement, coefficient in brackets[root][value].items():
                changed, sign = sorted_wedge(word[:position] + (replacement,) + word[position + 1:])
                if sign:
                    output[changed] += coefficient * sign
        return tuple((word, value) for word, value in output.items() if value)

    def action(root, polynomial):
        result = {}
        for word, value in polynomial.items():
            for target, coefficient in single_action(root, word):
                add(result, target, coefficient * value)
        return clean(result)

    def bracket_equations(polynomial):
        result = {}
        for word, value in polynomial.items():
            for i in range(len(word)):
                for j in range(i + 1, len(word)):
                    remainder = word[:i] + word[i + 1:j] + word[j + 1:]
                    sign = (-1) ** (i + j - 1)
                    for marked, coefficient in brackets[word[i]][word[j]].items():
                        add(result, (marked, remainder), sign * coefficient * value)
        return result

    assert dynkin_weight(LOWEST3) == (0, 0, -2, 0)
    assert dynkin_weight(LOWEST4) == (0, 0, -2, -1)
    assert sorted_wedge((18,) + LOWEST3) == (LOWEST4, 1)
    for lowest in (LOWEST3, LOWEST4):
        assert not clean(bracket_equations({lowest: Fraction(1)}))
        for lowering in native["lowering"]:
            assert not action(lowering, {lowest: Fraction(1)})
    raw_lowest3 = raw_weight(LOWEST3)
    denominators = []
    for weight in raw_weights:
        beta = tuple(x + y for x, y in zip(weight, raw_lowest3))
        denominator = 72 - inner(beta, tuple(x - y for x, y in zip(beta, twice_rho)))
        assert denominator.denominator == 1
        denominators.append(int(denominator))
    assert denominators[18] == 0
    for modulus in candidate["primes"]:
        assert all(value % modulus for value in denominators if value > 0)

    modular_records = {}
    for modulus in candidate["primes"]:
        path = args.input.parent / ("mod" + str(modulus) + ".txt")
        parsed = {}
        for line in path.read_text().splitlines():
            fields = line.split()
            assert len(fields) == 6
            weight = tuple(map(int, fields[0].split("_")))
            assert weight not in parsed
            parsed[weight] = list(map(int, fields[1:]))
        assert set(parsed) == set(expected_types)
        modular_records[modulus] = parsed

    reviews = []
    total_columns = 0
    for index, record in enumerate(records):
        highest = tuple(record["weight"])
        copies = record["scalar_copies"]
        count = record["kernel_dim"]
        total_columns += count
        assert len(record["pivot_masks"]) == count
        assert len(set(record["pivot_masks"])) == count
        rows = {mask_word(int(mask)): [Fraction(value) for value in row]
                for mask, row in record["seed_rows"].items()}
        assert all(len(word) == 4 and len(row) == count for word, row in rows.items())
        assert all(dynkin_weight(word) == tuple(x - y for x, y in zip(highest, FIRST_LABEL))
                   for word in rows)
        for i, mask in enumerate(record["pivot_masks"]):
            assert rows[mask_word(int(mask))] == [Fraction(i == j) for j in range(count)]
        for modulus, parsed in modular_records.items():
            before, after, scalar, paired, equations = parsed[highest]
            assert (before, after, scalar, paired) == (
                record["unconstrained_tensor_multiplicity"], count, copies, count * copies)

        native_checks = {"seed_bracket_rows": 0, "simple_power_equations": 0,
                         "reconstructed_words": 0, "mixed_rows": 0, "spin_rows": 0}
        for column in range(count):
            seed = {word: row[column] for word, row in rows.items() if row[column]}
            bracket = bracket_equations(seed)
            native_checks["seed_bracket_rows"] += len(bracket)
            assert not clean(bracket), (highest, column, "bracket")
            for i, raising in enumerate(native["raising"]):
                result = seed
                for _ in range(FIRST_LABEL[i] + 1):
                    result = action(raising, result)
                native_checks["simple_power_equations"] += 1
                assert not result, (highest, column, "simple power", i)

            tower = {18: seed}
            visiting = set()

            def reconstruct(colour):
                if colour in tower:
                    return tower[colour]
                assert colour not in visiting, "Casimir recurrence must be triangular"
                visiting.add(colour)
                denominator = denominators[colour]
                output = {}
                if denominator > 0:
                    for raising in positive:
                        lowering = opposite[raising]
                        metric = 2 * inverse[raising, lowering]
                        for previous, coefficient in brackets[lowering][colour].items():
                            for target, value in action(raising, reconstruct(previous)).items():
                                add(output, target, metric * coefficient * value / denominator)
                visiting.remove(colour)
                tower[colour] = clean(output)
                return tower[colour]

            for colour in range(52):
                reconstruct(colour)
            native_checks["reconstructed_words"] += sum(map(len, tower.values()))
            # Each second leg must still be in A4. This is stronger than
            # checking the initial seed's pure same-species equation alone.
            for polynomial in tower.values():
                assert not clean(bracket_equations(polynomial)), (highest, column, "tower bracket")

            mixed, spin = {}, {}
            for first, polynomial in tower.items():
                for second in range(52):
                    metric = 2 * inverse.get((first, second), 0)
                    if not metric:
                        continue
                    for word, value in polynomial.items():
                        extended, sign = sorted_wedge((second,) + word)
                        if sign:
                            add(spin, extended, sign * metric * value)
                        for position, entry in enumerate(word):
                            remainder = word[:position] + word[position + 1:]
                            for marked, coefficient in brackets[second][entry].items():
                                add(mixed, (marked, remainder), (-1) ** position * metric * coefficient * value)
            native_checks["mixed_rows"] += len(mixed)
            native_checks["spin_rows"] += len(spin)
            assert not clean(mixed), (highest, column, "mixed")
            assert not clean(spin), (highest, column, "spin")

        reviews.append({"weight": list(highest), "scalar_copies": copies,
                        "independent_rational_kernel_columns": count,
                        "independence": "identity on every declared pivot row",
                        "matched_modular_upper_dimensions": [count] * len(candidate["primes"]),
                        **native_checks})
        if count or (index + 1) % 20 == 0:
            print(json.dumps({"checked_types": index + 1, "weight": highest,
                              "kernel": count, "cpu_seconds": process_time() - started}), flush=True)

    paired = sum(row["scalar_copies"] * row["independent_rational_kernel_columns"] for row in reviews)
    assert paired == candidate["paired_kernel_dimension_candidate"]
    answer = {
        "passed": True,
        "input_sha256": digest(args.input),
        "native_compressed_sha256": sha256(raw).hexdigest(),
        "independent_character_sha256": digest(character_path),
        "reviewer_sha256": digest(Path(__file__)),
        "prime_moduli_checked": candidate["primes"],
        "modular_log_sha256": {str(p): digest(args.input.parent / ("mod" + str(p) + ".txt"))
                               for p in candidate["primes"]},
        "complete_scalar_types": len(reviews),
        "complete_scalar_copies": sum(expected_types.values()),
        "nonzero_ghost_partner_types": sum(row["independent_rational_kernel_columns"] > 0 for row in reviews),
        "independent_ghost_columns": total_columns,
        "paired_kernel_dimension": paired,
        "records": reviews,
        "scope": "Every pure-ghost seed, all reconstructed mixed and spin equations, and rational independence. Full matter/differentiated-scalar Ward equations and higher lift decisions remain open.",
        "new_score_credit": 0,
    }
    args.out.write_text(json.dumps(answer, indent=2) + "\n")
    print(json.dumps({"passed": True, "paired_kernel_dimension": paired,
                      "independent_ghost_columns": total_columns,
                      "cpu_seconds": process_time() - started}), flush=True)


if __name__ == "__main__":
    main()
