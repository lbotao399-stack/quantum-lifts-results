"""Check the second reverse Taylor Ward identity in the native SU(3) complex.

No second correction to the reverse Taylor operator is inserted.  The four
composites Q2 P0, P0 Q2, Q1 P1 and P1 Q1 are evaluated independently over Q.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ACTIVE = HERE.parents[1]
RUNTIME = "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work"
INPUTS = {
    "algorithms/su3_j30_classical_ranks/bmn_return/reverse_ward.py":
        "8dbe07ccc7c5a3da26b50e46e7cdb35af607bfde766232cd9f4ab9ac4246a390",
    RUNTIME + "/so8-protected/q2d_exact.py":
        "82c3e784224d31ca4b71b8d79775f1c9751b633ee3c5ec8132b598e313115af8",
    RUNTIME + "/upstream/q2bmn.py":
        "c7cf501e540c80ac89913e60a0832d179e397901ab5e19bfac51303859ed8c69",
    RUNTIME + "/so8-protected/q1d_exact.py":
        "ff16e187f31f63888550ad2e2caabc81bf2b6c96a6046b093430da84c643e739",
    RUNTIME + "/so8-bmn/vendor/fortuity/full/letters.py":
        "0b3561e55f22d5135f2a04ba2996f1652e92af135556a7388fd423974072c8c5",
    RUNTIME + "/so8-bmn/vendor/fortuity/full/q1.py":
        "cdcb3b6cef93c8253f65ffe17b3f129a3abba320eae8d881055635c3cae05acb",
    RUNTIME + "/so8-bmn/vendor/fortuity/full/words.py":
        "779c524c1283715feb6fe03d50fa8b23d596f04d134d791daa8394524d2a5dc8",
}
FIRST_COEFFICIENTS = "algorithms/su_full_jet_census_20261206/data/reverse-ward-nine.json"
FIRST_REPLAY = "algorithms/su_full_jet_census_20261206/data/reverse-ward-nine-native.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


class Operators:
    def __init__(self, repository):
        for name, expected in INPUTS.items():
            if digest(repository / name) != expected:
                raise ValueError("Different pinned native input: " + name)
        sys.path.insert(0, str(repository / "algorithms/su3_j30_classical_ranks/bmn_return"))
        import reverse_ward
        from q2d_exact import jet_terms, triple_rule, _reorder_sign
        self.old = reverse_ward
        self.jet_terms, self.triple_rule, self.reorder = jet_terms, triple_rule, _reorder_sign
        self.colour = reverse_ward.traceless_matrices()
        self.ward = reverse_ward.Ward(self.colour, 0, 1)
        record = json.loads((ACTIVE / FIRST_COEFFICIENTS).read_bytes())
        replay = json.loads((ACTIVE / FIRST_REPLAY).read_bytes())
        encoded = json.dumps(record["coefficients"], separators=(",", ":")).encode()
        if ((record["spin"], record["flavour"], record["degree"]) != (0, 1, 9)
                or replay["degree"] != 9 or replay["input_colours"] != list(range(8))
                or replay["equations"] != 9674274
                or replay["coefficient_sha256"] != sha256(encoded).hexdigest()
                or any(INPUTS.get(name) != value for name, value in record["input_sha256"].items())):
            raise ValueError("The complete first-order Ward certificate differs")
        self.first = reverse_ward.decode(record["coefficients"])

    @cache
    def colour_chain(self, a, b, c):
        out = {}
        # Native coordinate form of f_{a P A} f_{b P Q} f_{c Q C}.
        for u, v in product(self.colour.indices, repeat=2):
            for r, x in enumerate(self.colour.inverse[u]):
                if not x:
                    continue
                for s, y in enumerate(self.colour.inverse[v]):
                    if not y:
                        continue
                    middle = self.colour.bracket[r][s].get(b, 0)
                    if not middle:
                        continue
                    for i, f in self.colour.rotate(a, u):
                        for j, g in self.colour.rotate(c, v):
                            self.old.add(out, (i, j), x * y * middle * f * g)
        return tuple(out.items())

    @cache
    def q2_three(self, tokens):
        out = {}
        parity = [self.old.is_ferm(t[0]) for t in tokens]
        for middle in range(3):
            left, right = [i for i in range(3) if i != middle]
            (x, a), (y, b), (z, c) = [tokens[i] for i in (left, middle, right)]
            sign = self.reorder(list(range(3)), [left, middle, right], lambda i: parity[i])
            for theta, sd, se in self.triple_rule(x[2], y[2], z[2]):
                for jet, dd, de in self.jet_terms((x[:2], y[:2], z[:2])):
                    for (i, j), colour in self.colour_chain(a, b, c):
                        self.old.term(out, ((dd + (sd,), i), (de + (se,), j)),
                                      -Fraction(theta * sign * colour, 6) * jet)
        return tuple((word, value) for (_, word), value in out.items())

    @cache
    def q(self, word, order):
        if order == 0:
            return tuple(self.ward.one(word, True))
        if order == 1:
            return tuple((w, c) for (_, w), c in self.ward.two(word, False).items())
        if order != 2:
            raise ValueError("Only the three specified native supercharges occur")
        out = {}
        parity = [self.old.is_ferm(t[0]) for t in word]
        for triple in combinations(range(len(word)), 3):
            rest = tuple(i for i in range(len(word)) if i not in triple)
            sign = self.reorder(list(range(len(word))), list(triple + rest), lambda i: parity[i])
            for new, value in self.q2_three(tuple(word[i] for i in triple)):
                self.old.term(out, new + tuple(word[i] for i in rest), sign * value)
        return tuple((w, c) for (_, w), c in out.items())

    @cache
    def p(self, word, order):
        if order == 0:
            return tuple(self.ward.one(word, False))
        if order != 1:
            raise ValueError("No second reverse-Taylor correction is supplied")
        out = {}
        for (key, w), value in self.ward.two(word, True).items():
            self.old.add(out, w, value * self.first.get(key, 0))
        return tuple(out.items())

    def defect(self, word):
        terms = []
        for qo, po in ((2, 0), (1, 1)):
            for outer, inner in ((lambda w: self.q(w, qo), lambda w: self.p(w, po)),
                                 (lambda w: self.p(w, po), lambda w: self.q(w, qo))):
                value = {}
                for w, x in inner(word):
                    for z, y in outer(w):
                        self.old.add(value, z, x * y)
                terms.append(value)
        residual = {}
        for part in terms:
            for word, value in part.items():
                self.old.add(residual, word, value)
        return residual, terms

    def clear_coordinate_caches(self):
        self.q.cache_clear()
        self.p.cache_clear()
        self.q2_three.cache_clear()
        self.old.canonical.cache_clear()


def calculate(repository, first_colours):
    if not first_colours or len(set(first_colours)) != len(first_colours) or min(first_colours) < 0 or max(first_colours) > 7:
        raise ValueError("Use distinct labels of the eight native traceless colours")
    op = Operators(repository)
    letters = op.old.letters(7)
    totals = Counter()
    checksum = sha256()
    completed = 0
    for length in (2, 3):
        for labels in combinations_with_replacement(letters, length):
            if sum(map(op.old.letter_degree, labels)) > 7:
                continue
            # These are exact charge-zero exclusions: the output must contain
            # nonnegative theta multiplicities after subtracting (2,1,2).
            if any(sum(i in letter[2] for letter in labels) < (1 if i == 1 else 2)
                   for i in range(3)):
                continue
            totals["letter_multisets"] += 1
            for colours in product(first_colours, *[range(8) for _ in range(length - 1)]):
                word = tuple(zip(labels, colours))
                if not op.old.canonical(word)[0]:
                    continue
                residual, terms = op.defect(word)
                if residual:
                    raise ArithmeticError(("Nonzero complete order-two Ward residual", word, residual))
                keys = set().union(*(part.keys() for part in terms))
                totals["inputs"] += 1
                totals["equations"] += len(keys)
                totals[f"{length}_letter_inputs"] += 1
                totals["nonzero_composite_coefficients"] += sum(map(len, terms))
                for index, part in enumerate(terms):
                    totals[f"composite_{index}_coefficients"] += len(part)
                checksum.update(repr((word, tuple(tuple((z, str(c)) for z, c in sorted(part.items()))
                                                   for part in terms))).encode())
            completed += 1
            if completed % 8 == 0:
                op.clear_coordinate_caches()
    return dict(colours=3, maximum_input_slots=7, first_colours=first_colours, counts=totals,
                composite_coefficient_sha256=checksum.hexdigest(), native_input_sha256=INPUTS,
                first_order_input_sha256={name: digest(ACTIVE / name) for name in (FIRST_COEFFICIENTS, FIRST_REPLAY)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True, help="Checkout containing the pinned native source files")
    parser.add_argument("--first-colours", type=int, nargs="+", required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(), args.first_colours)
    raw = (json.dumps(record, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The complete rational Ward receipt differs")
    print(dict(record["counts"]))
