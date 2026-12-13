"""Independent tuple-based check of all native marked ghost factors.

This checker imports no producer module, C++ header, bit-mask action,
elimination code, or Casimir-recursion implementation. Native Lie data and
the independently certified rational input columns are shared inputs.
"""
import argparse
import base64
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic_ns, process_time_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(data):
    return sha256(data).hexdigest()


def wedge(word):
    if len(set(word)) != len(word):
        return (), 0
    sign = (-1) ** sum(word[i] > word[j] for i in range(len(word))
                      for j in range(i + 1, len(word)))
    return tuple(sorted(word)), sign


def word_from_mask(mask):
    assert 0 <= mask < (1 << 52)
    return tuple(i for i in range(52) if mask & (1 << i))


def plus(target, key, row, coefficient):
    if not coefficient:
        return
    if key not in target:
        target[key] = [coefficient * x for x in row]
    else:
        previous = target[key]
        for i, x in enumerate(row):
            previous[i] += coefficient * x


def clean(values):
    return {key: row for key, row in values.items() if any(row)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE / "data/marked-ghosts.txt.gz")
    parser.add_argument("--output", type=Path, default=HERE / "review-receipt.json")
    args = parser.parse_args()
    started, cpu_started = monotonic_ns(), process_time_ns()
    raw = base64.b64decode((ROOT / "algorithms/f4_seventh_extension_20261212/native.b64").read_bytes())
    assert digest(raw) == "2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b"
    native = json.loads(gzip.decompress(raw))
    brackets = [[{} for _ in range(52)] for _ in range(52)]
    for a, b, row in native["brackets"]:
        brackets[a][b] = dict(row)
        brackets[b][a] = {key: -value for key, value in row}
    metric = {(a, b): int(value) for a, b, value in native["metric"]}
    inverse = {(a, b): Fraction(value) for a, b, value in native["inverse"]}
    twice_inverse = {key: int(2 * value) for key, value in inverse.items()}
    assert all(twice_inverse[key] == 2 * value for key, value in inverse.items())
    raw_weights = [tuple(brackets[h][i].get(i, 0) for h in range(4)) for i in range(52)]
    root_index = {weight: i for i, weight in enumerate(raw_weights) if i >= 4}
    positive = [i for i in range(4, 52) if raw_weights[i] > (0, 0, 0, 0)]
    negative = {i: root_index[tuple(-value for value in raw_weights[i])] for i in positive}
    twice_rho = tuple(sum(raw_weights[i][j] for i in positive) for j in range(4))
    coroots = []
    for raising, lowering in zip(native["raising"], native["lowering"]):
        h = brackets[raising][lowering]
        denominator = sum(value * raw_weights[raising][j] for j, value in h.items())
        coroots.append(tuple(Fraction(2 * h.get(j, 0), denominator) for j in range(4)))

    @cache
    def weight(word):
        return tuple(sum(raw_weights[i][j] for i in word) for j in range(4))

    @cache
    def labels(word):
        raw_value = weight(word)
        result = tuple(sum(x * y for x, y in zip(raw_value, h)) for h in coroots)
        assert all(value.denominator == 1 for value in result)
        return tuple(map(int, result))

    def inner(a, b):
        return sum(x * y * inverse.get((i, j), 0)
                   for i, x in enumerate(a) for j, y in enumerate(b))

    @cache
    def exterior_action(root, word):
        result = Counter()
        for slot, a in enumerate(word):
            for b, value in brackets[root][a].items():
                changed, sign = wedge(word[:slot] + (b,) + word[slot + 1:])
                if sign:
                    result[changed] += sign * value
        return tuple((key, value) for key, value in result.items() if value)

    def exterior_polynomial_action(root, polynomial):
        result = {}
        for word, row in polynomial.items():
            for changed, coefficient in exterior_action(root, word):
                plus(result, changed, row, coefficient)
        return clean(result)

    def marked_action(root, polynomial):
        result = {}
        for (mark, word), row in polynomial.items():
            for changed, coefficient in brackets[root][mark].items():
                plus(result, (changed, word), row, coefficient)
            for changed, coefficient in exterior_action(root, word):
                plus(result, (mark, changed), row, coefficient)
        return clean(result)

    low3, low4 = (11, 12, 42), (11, 12, 18, 42)
    assert labels(low3) == (0, 0, -2, 0)
    assert labels(low4) == (0, 0, -2, -1)
    assert wedge((18,) + low3) == (low4, 1)
    denominators = []
    for entry in raw_weights:
        beta = tuple(x + y for x, y in zip(entry, weight(low3)))
        denominator = 72 - inner(beta, tuple(x - y for x, y in zip(beta, twice_rho)))
        assert denominator.denominator == 1
        denominators.append(int(denominator))

    source_dir = ROOT / "algorithms/f4_to80_20261213/data"
    manifest = json.loads((source_dir / "manifest.json").read_text())
    archive = (source_dir / "exact.json.gz").read_bytes()
    assert digest(archive) == manifest["archives"]["exact.json.gz"]["sha256"]
    certificate_text = json.loads(gzip.decompress(archive))["exact-kernels.json"]
    assert digest(certificate_text.encode()) == "75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c"
    certificate = json.loads(certificate_text)
    assert certificate["all_rational_reconstructions_succeeded"]
    expected = {tuple(record["weight"]): record for record in certificate["records"]}
    summaries = []
    with gzip.open(args.input, "rt") as stream:
        assert int(stream.readline()) == 190
        for index in range(190):
            header = list(map(int, stream.readline().split()))
            assert len(header) == 8
            highest = tuple(header[:4])
            dimension, copies, nrows, denominator = header[4:]
            record = expected[highest]
            assert dimension == record["kernel_dim"] and copies == record["scalar_copies"]
            assert denominator > 0
            polynomial = {}
            for _ in range(nrows):
                row = list(map(int, stream.readline().split()))
                assert len(row) == 2 + dimension
                mark, mask = row[:2]
                word = word_from_mask(mask)
                assert 0 <= mark < 52 and len(word) == 4 and any(row[2:])
                key = mark, word
                assert key not in polynomial
                polynomial[key] = row[2:]
                assert labels((mark,) + word) == tuple(x + y for x, y in zip(highest, labels(low3)))

            # Recover the literal contraction against e_a wedge low3.
            contracted = [{} for _ in range(52)]
            for (mark, word), row in polynomial.items():
                for a in range(52):
                    plus(contracted[a], word, row, metric.get((a, mark), 0))
            contracted = [clean(value) for value in contracted]
            source_seed = {word_from_mask(int(mask)): [Fraction(value) for value in row]
                           for mask, row in record["seed_rows"].items()}
            assert set(contracted[18]) == set(source_seed)
            for word, row in contracted[18].items():
                assert [Fraction(value, denominator) for value in row] == source_seed[word]
            for column, mask in enumerate(record["pivot_masks"]):
                assert contracted[18][word_from_mask(int(mask))] == \
                    [denominator * (column == j) for j in range(dimension)]

            # Check the complete native Casimir recurrence without using its
            # production implementation to reconstruct candidate values.
            recurrence_rows = 0
            for a in range(52):
                if denominators[a] <= 0:
                    if a != 18:
                        assert not contracted[a]
                    continue
                equation = {word: [denominators[a] * x for x in row]
                            for word, row in contracted[a].items()}
                for raising in positive:
                    lowering = negative[raising]
                    coefficient = twice_inverse[raising, lowering]
                    for b, bracket in brackets[lowering][a].items():
                        for word, row in exterior_polynomial_action(raising, contracted[b]).items():
                            plus(equation, word, row, -coefficient * bracket)
                recurrence_rows += len(equation)
                assert not clean(equation), (highest, "recurrence", a)

            # The A3 lowest-line presentation is a full tensor check, not
            # merely a test of the seed from the previous A4 presentation.
            power_rows = 0
            for root, power in zip(native["raising"], (1, 1, 3, 1)):
                equation = polynomial
                for _ in range(power):
                    equation = marked_action(root, equation)
                    power_rows += len(equation)
                assert not equation, (highest, "A3 presentation", root)

            second_bracket, mixed, spin = {}, {}, {}
            for (mark, word), row in polynomial.items():
                extended, sign = wedge((mark,) + word)
                plus(spin, extended, row, sign)
                for i, a in enumerate(word):
                    remainder = word[:i] + word[i + 1:]
                    for changed, coefficient in brackets[mark][a].items():
                        plus(mixed, (changed, remainder), row, (-1) ** i * coefficient)
                    for j in range(i + 1, len(word)):
                        remainder2 = word[:i] + word[i + 1:j] + word[j + 1:]
                        for changed, coefficient in brackets[a][word[j]].items():
                            plus(second_bracket, (mark, changed, remainder2), row,
                                 (-1) ** (i + j - 1) * coefficient)
            assert not clean(second_bracket), (highest, "second A4 factor")
            assert not clean(mixed), (highest, "mixed bracket")
            assert not clean(spin), (highest, "spin transfer")
            summaries.append({"weight": list(highest), "scalar_copies": copies,
                              "ghost_columns": dimension, "marked_coordinate_rows": nrows,
                              "nonzero_coefficients": sum(sum(x != 0 for x in row) for row in polynomial.values()),
                              "common_denominator": str(denominator),
                              "recurrence_rows_checked": recurrence_rows,
                              "intermediate_power_rows": power_rows,
                              "second_bracket_rows": len(second_bracket),
                              "mixed_bracket_rows": len(mixed), "spin_rows": len(spin)})
            print(index, highest, dimension, nrows, "exact", flush=True)
        assert not stream.read().strip()

    assert len(summaries) == 190
    assert sum(row["ghost_columns"] for row in summaries) == 182
    assert sum(row["ghost_columns"] * row["scalar_copies"] for row in summaries) == 30112
    totals = {name: sum(row[name] for row in summaries) for name in (
        "ghost_columns", "marked_coordinate_rows", "nonzero_coefficients", "recurrence_rows_checked",
        "intermediate_power_rows", "second_bracket_rows", "mixed_bracket_rows", "spin_rows")}
    receipt = {"passed": True, "input_sha256": digest(args.input.read_bytes()),
               "reviewer_sha256": digest(Path(__file__).read_bytes()),
               "native_compressed_sha256": digest(raw),
               "original_rational_certificate_sha256": digest(certificate_text.encode()),
               "checks": totals, "complete_input_types": 190,
               "original_domain_dimension_retained": 30112,
               "old_homogeneous_dual_coordinates_required": 2,
               "composed_compatibility_rows_required": 2,
               "records": summaries, "elapsed_nanoseconds": monotonic_ns() - started,
               "cpu_nanoseconds": process_time_ns() - cpu_started,
               "peak_resident_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               "scope": "All marked ghost factors satisfy full native equations and recover all certified input columns. The complete nine-scalar tensors and full differentiated-scalar/matter solve remain open.",
               "score_credit": 0}
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(totals), flush=True)


if __name__ == "__main__":
    main()
