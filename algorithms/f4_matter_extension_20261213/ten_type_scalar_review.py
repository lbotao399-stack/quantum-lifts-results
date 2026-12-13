"""Batched exact independent checks of complete scalar and marked tensors.

This extends the independent tuple-based pilot check. It imports only that
review's arithmetic and pinned native input, never the C++ producer or its
recurrences. Every selected scalar column is checked against all highest
equations, both adjacent transfers and every literal marked coordinate.
Partial column batches never certify the remaining columns.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
import os
from pathlib import Path
import resource
import signal
from time import monotonic_ns, process_time_ns

from flint import fmpq, fmpq_mat

from ten_type_native import Native, HERE, ROOT, TYPES, OUTPUT, FIRST_LABELS, mask_word
from scalar_pilot_review import nullspace, wedge


LOWER_LABELS = ((1, 0, 0, 0), (0, 1, 0, 0))


def digest(path):
    value = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b""):
            value.update(block)
    return value.hexdigest()


def atomic_write(path, value):
    temporary = path.with_suffix(path.suffix+".writing")
    temporary.write_text(json.dumps(value, indent=2)+"\n")
    temporary.replace(path)


def rational(value):
    return fmpq(value.numerator, value.denominator) if isinstance(value, Fraction) else fmpq(value)


def add(target, key, row, coefficient=1):
    if not coefficient:
        return
    coefficient = rational(coefficient)
    if key not in target:
        value = [coefficient*x for x in row]
    else:
        value = [a+coefficient*b for a, b in zip(target[key], row)]
    if any(value):
        target[key] = value
    elif key in target:
        del target[key]


class ScalarReview:
    def __init__(self):
        self.native = Native()
        self.words = {degree: defaultdict(list) for degree in (2, 3)}
        for degree, groups in self.words.items():
            for word in combinations(range(52), degree):
                groups[self.native.labels(word)].append(word)
        self.triples = [self.lowest_line(3, highest) for highest in FIRST_LABELS]
        self.pairs = [self.lowest_line(2, highest) for highest in LOWER_LABELS]

    @cache
    def exterior_metric(self, left, right):
        if not left:
            return int(not right)
        return sum((-1)**j*self.native.metric.get((left[0], b), 0)
                   *self.exterior_metric(left[1:], right[:j]+right[j+1:])
                   for j, b in enumerate(right))

    def lowest_line(self, degree, highest):
        words = self.words[degree][tuple(-x for x in highest)]
        equations = {}
        for column, word in enumerate(words):
            for simple, root in enumerate(self.native.data["lowering"]):
                for changed, coefficient in self.native.action(root, word):
                    equations.setdefault((simple, changed), [0]*len(words))[column] += coefficient
        kernel = nullspace(list(equations.values()), len(words))
        assert kernel and len(kernel[0]) == 1
        denominator = lcm(*(row[0].denominator for row in kernel))
        low = {word: int(row[0]*denominator) for word, row in zip(words, kernel) if row[0]}
        high = {}
        for word, coefficient in low.items():
            changed, sign = wedge(tuple(self.native.theta[a][0] for a in word))
            for a in word:
                sign *= self.native.theta[a][1]
            high[changed] = sign*coefficient
        norm = sum(a*b*self.exterior_metric(x, y) for x, a in low.items() for y, b in high.items())
        assert norm > 0
        return low, high, norm

    def read_scalar(self, path, highest, copies, start, stop):
        scalar, seen, count = [{} for unused in range(5)], set(), 0
        with path.open() as stream:
            assert int(stream.readline()) == copies
            for line in stream:
                fields = line.split()
                assert len(fields) == copies+3
                branch, first, second = map(int, fields[:3])
                assert 0 <= branch < 5 and 0 <= first < 2**52 and 0 <= second < 2**52
                word = mask_word(first), mask_word(second)
                assert len(word[0]) == len(word[1]) == 3
                assert (branch, word) not in seen
                seen.add((branch, word))
                assert self.native.labels(word[0]+word[1]) == tuple(x-y for x, y in zip(highest, FIRST_LABELS[branch]))
                row = [fmpq(fields[3+i]) for i in range(start, stop)]
                if any(row):
                    scalar[branch][word] = row
                count += 1
        return scalar, count

    def verify_membership(self, scalar):
        highest_equations = 0
        for branch, part in enumerate(scalar):
            for root, power in zip(self.native.data["raising"], FIRST_LABELS[branch]):
                value = part
                for unused in range(power+1):
                    value = self.native.act_pair(root, value)
                assert not value, (branch, "highest presentation")
                highest_equations += 1
            transfer = {}
            for (first, second), row in part.items():
                for i, a in enumerate(first):
                    changed, sign = wedge((a,)+second)
                    if sign:
                        add(transfer, (first[:i]+first[i+1:], changed), row, (-1)**i*sign)
            assert not transfer, (branch, "second-third transfer")

        first_transfer = {}
        reconstructed_coordinates = 0
        for branch, part in enumerate(scalar):
            if not part:
                continue
            unused_low, high, norm = self.triples[branch]
            for lower, (low2, unused_high2, unused_norm2) in enumerate(self.pairs):
                @cache
                def contraction(a):
                    source = tuple(x-y for x, y in zip(LOWER_LABELS[lower], self.native.labels((a,))))
                    denominator = self.native.casimir(FIRST_LABELS[branch])-self.native.casimir(source)
                    if denominator < 0:
                        return {}
                    if denominator == 0:
                        if source != FIRST_LABELS[branch]:
                            return {}
                        coefficient = 0
                        for word, value in low2.items():
                            changed, sign = wedge((a,)+word)
                            if sign:
                                coefficient += sum(value*sign*x*self.exterior_metric(changed, high_word)
                                                   for high_word, x in high.items())
                        coefficient = fmpq(coefficient, norm)
                        return {word: [coefficient*x for x in row] for word, row in part.items()} if coefficient else {}
                    result = {}
                    for raising in self.native.positive:
                        lowering = self.native.opposite[raising]
                        for previous, coefficient in self.native.brackets[lowering][a].items():
                            scale = 2*self.native.inverse[raising, lowering]*coefficient/denominator
                            for word, row in self.native.act_pair(raising, contraction(previous)).items():
                                add(result, word, row, scale)
                    return result
                for a in range(52):
                    values = contraction(a)
                    reconstructed_coordinates += len(values)
                    for (first, second), row in values.items():
                        for b in range(52):
                            coefficient = self.native.inverse.get((a, b), 0)
                            if not coefficient:
                                continue
                            changed, sign = wedge((b,)+first)
                            if sign:
                                add(first_transfer, (lower, changed, second), row, coefficient*sign)
                contraction.cache_clear()
        assert not first_transfer, "full first-second transfer"
        return dict(highest_presentations_checked=highest_equations,
                    second_third_transfer_residual_rows=0, first_second_transfer_residual_rows=0,
                    first_transfer_reconstructed_coordinates=reconstructed_coordinates)

    def read_marked(self, path, copies, start, stop):
        result, seen = [{} for unused in range(5)], set()
        with path.open() as stream:
            columns, expected_rows = map(int, stream.readline().split())
            assert columns == copies
            for line in stream:
                fields = line.split()
                assert len(fields) == copies+4
                branch, colour, first, second = map(int, fields[:4])
                assert 0 <= branch < 5 and 0 <= colour < 52
                assert 0 <= first < 2**52 and 0 <= second < 2**52
                key = branch, colour, mask_word(first), mask_word(second)
                assert len(key[2]) == 3 and len(key[3]) == 2 and key not in seen
                seen.add(key)
                row = [fmpq(fields[4+i]) for i in range(start, stop)]
                if any(row):
                    result[branch][key] = row
        assert len(seen) == expected_rows
        return result, expected_rows

    def verify_marked(self, scalar, highest, saved):
        top, seeds = self.native.adjoint_seeds(highest, OUTPUT)
        assert len(top) == 1 and seeds == ((Fraction(1),),)
        top_colour = top[0]
        compared = 0
        for branch, part in enumerate(scalar):
            @cache
            def coupled(colour):
                if colour == top_colour:
                    return part
                source = tuple(x-y for x, y in zip(OUTPUT, self.native.labels((colour,))))
                denominator = self.native.casimir(highest)-self.native.casimir(source)
                if denominator <= 0:
                    return {}
                result = {}
                for raising in self.native.positive:
                    lowering = self.native.opposite[raising]
                    for previous in range(52):
                        coefficient = self.native.brackets[raising][previous].get(colour, 0)
                        if coefficient:
                            scale = -2*self.native.inverse[raising, lowering]*coefficient/denominator
                            for word, row in self.native.act_pair(lowering, coupled(previous)).items():
                                add(result, word, row, scale)
                return result
            marked = {}
            for colour in range(52):
                for (first, second), row in coupled(colour).items():
                    for position, a in enumerate(second):
                        for changed, coefficient in self.native.brackets[colour][a].items():
                            add(marked, (branch, changed, first, second[:position]+second[position+1:]),
                                row, (-1)**position*coefficient)
            assert marked == saved[branch], (branch, "complete literal marked map")
            compared += len(marked)
            coupled.cache_clear()
            saved[branch].clear()
        return compared


def independent_minor(path, copies):
    prime, basis, selected, labels = 1000003, {}, [], []
    with path.open() as stream:
        assert int(stream.readline()) == copies
        for line in stream:
            fields = line.split()
            assert len(fields) == copies+3
            row = [Fraction(value) for value in fields[3:]]
            modular = [value.numerator*pow(value.denominator, -1, prime) % prime for value in row]
            for pivot, vector in sorted(basis.items()):
                scale = modular[pivot]
                if scale:
                    modular = [(a-scale*b) % prime for a, b in zip(modular, vector)]
            pivot = next((i for i, value in enumerate(modular) if value), None)
            if pivot is not None:
                inverse = pow(modular[pivot], -1, prime)
                basis[pivot] = [value*inverse % prime for value in modular]
                selected.append(row)
                labels.append(list(map(int, fields[:3])))
            if len(selected) == copies:
                break
    assert len(selected) == copies
    matrix = [[str(value) for value in row] for row in selected]
    determinant = fmpq_mat(matrix).det()
    assert determinant
    return dict(selected_coordinate_labels=labels, full_rational_coordinate_minor=matrix,
                exact_rational_determinant=str(determinant), rank=copies,
                modular_selection_only=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--weight", type=int, nargs=4, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--columns", type=int, nargs=2)
    args = parser.parse_args()
    assert not args.output.exists(), "Preserve earlier review attempts; select a fresh output path"
    registration_path = HERE/"TEN_TYPE_SCALAR_REVIEW_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    for name, expected in registration["source_sha256"].items():
        assert digest(ROOT/name) == expected
    highest = tuple(args.weight)
    assert highest in TYPES
    copies = TYPES[highest][0]
    start, stop = args.columns if args.columns else (0, copies)
    assert 0 <= start < stop <= copies
    character_path = ROOT/"algorithms/physical_to80_20261213/f4_schur333.json"
    assert digest(character_path) == registration["complete_character_sha256"]
    character = json.loads(character_path.read_bytes())
    assert next(row["multiplicity"] for row in character["decomposition"]
                if tuple(row["highest_weight"]) == highest) == copies
    budget = registration["resources"]
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS, (budget["address_space_bytes"],)*2)
    resource.setrlimit(resource.RLIMIT_CPU, (budget["cpu_seconds"], budget["cpu_seconds"]+1))
    def expired(unused_signal, unused_frame):
        raise TimeoutError("Independent scalar review reached its registered elapsed cap")
    signal.signal(signal.SIGALRM, expired)
    signal.alarm(budget["elapsed_seconds"])
    scalar_path, marked_path = args.work/"scalar.txt", args.work/"marked.txt"
    started, cpu_started = monotonic_ns(), process_time_ns()
    result = dict(schema="f4-ten-type-independent-scalar-batches-v1",
                  registration_sha256=digest(registration_path), input_weight=list(highest),
                  complete_scalar_multiplicity=copies, requested_columns=[start, stop],
                  scalar_sha256=digest(scalar_path), marked_sha256=digest(marked_path),
                  batches=[], status="running", complete_scalar_basis_verified=False,
                  complete_marked_factor_verified=False, score_credit=0)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    atomic_write(args.output, result)
    try:
        result["coordinate_independence"] = independent_minor(scalar_path, copies)
        review = ScalarReview()
        for left in range(start, stop, budget["column_batch_width"]):
            right = min(stop, left+budget["column_batch_width"])
            scalar, rows = review.read_scalar(scalar_path, highest, copies, left, right)
            checks = review.verify_membership(scalar)
            marked, marked_rows = review.read_marked(marked_path, copies, left, right)
            checks["nonzero_marked_rows_compared_in_batch"] = review.verify_marked(scalar, highest, marked)
            checks.update(columns=[left, right], all_scalar_file_rows=rows, all_marked_file_rows=marked_rows,
                          all_highest_and_both_transfer_equations_passed=True,
                          complete_literal_marked_coefficients_agree=True)
            result["batches"].append(checks)
            result.update(elapsed_nanoseconds=monotonic_ns()-started, cpu_nanoseconds=process_time_ns()-cpu_started,
                          peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            atomic_write(args.output, result)
            print(json.dumps(checks), flush=True)
        assert digest(scalar_path) == result["scalar_sha256"] and digest(marked_path) == result["marked_sha256"]
        complete = start == 0 and stop == copies
        result.update(status="verified_full_type" if complete else "verified_complete_column_batch",
                      complete_scalar_basis_verified=complete, complete_marked_factor_verified=complete)
    except BaseException as error:
        result.update(status="incomplete", failure_type=type(error).__name__, failure=str(error))
        atomic_write(args.output, result)
        raise
    finally:
        signal.alarm(0)
    atomic_write(args.output, result)
    print(json.dumps({key: result[key] for key in ("status", "input_weight", "requested_columns",
                                                 "complete_scalar_basis_verified", "complete_marked_factor_verified")}), flush=True)


if __name__ == "__main__":
    main()
