"""Two explicit complete length-five classes at dotted-first (6,5,1,0,0).

Use literal relative-jet trace polynomials and two independently implemented
classical/diagonal coefficient engines pinned from the previous public branch.
All coefficients are integers. No finite-colour relation is dropped: exact
native closure precedes the two independent diagonal coefficient witnesses.
"""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
import importlib.util
from math import comb
from pathlib import Path
import json
import sys

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
INPUTS = PACKAGE / "inputs/prior_literal"


def load_inputs():
    manifest = json.loads((INPUTS / "manifest.json").read_bytes())
    for name, value in manifest["files"].items():
        assert sha256((INPUTS/name).read_bytes()).hexdigest() == value
    modules = {}
    for name in ("pure", "mixed", "review_coefficients"):
        spec = importlib.util.spec_from_file_location(name, INPUTS/(name+".py"))
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        modules[name] = module
    return manifest, modules["mixed"], modules["review_coefficients"]


def add(counter, key, value):
    if value:
        counter[key] += value
        if not counter[key]:
            del counter[key]


def calculate():
    manifest, production, independent = load_inputs()

    def canonical(poly):
        result = Counter()
        for word, coefficient in poly.items():
            sign, normalized = production.canon(word)
            assert (sign, normalized) == independent.normalize(word)
            if sign:
                add(result, normalized, sign*coefficient)
        return dict(result)

    two = canonical({(((1, 0, 0), (0, 1, 0)),): 1})
    three = canonical({(((0, 0, 1), (1, 0, 0), (0, 1, 0)),): 1,
                       (((0, 0, 1), (0, 1, 0), (1, 0, 0)),): -1})

    def letter_operation(poly, operation):
        result = Counter()
        for word, coefficient in poly.items():
            for i, trace in enumerate(word):
                for j, letter in enumerate(trace):
                    changed, factor = operation(letter)
                    if not factor:
                        continue
                    new = word[:i] + (trace[:j]+(changed,)+trace[j+1:],) + word[i+1:]
                    sign, new = production.canon(new)
                    assert (sign, new) == independent.normalize(word[:i] + (trace[:j]+(changed,)+trace[j+1:],) + word[i+1:])
                    if sign:
                        add(result, new, coefficient*factor*sign)
        return dict(result)

    @cache
    def derivative(which, plus, minus):
        if not plus and not minus:
            return two if which == 2 else three
        direction = 0 if plus else 1
        previous = derivative(which, plus-int(direction == 0), minus-int(direction == 1))
        def translate(letter):
            result = list(letter)
            result[direction] += 1
            return tuple(result), result[direction]
        return letter_operation(previous, translate)

    def multiply(left, right):
        result = Counter()
        for a, x in left.items():
            for b, y in right.items():
                sign, normalized = production.canon(a+b)
                assert (sign, normalized) == independent.normalize(a+b)
                if sign:
                    add(result, normalized, sign*x*y)
        return result

    representatives = []
    for extra_on_first in (False, True):
        result = Counter()
        for i in range(4):
            left = derivative(2, 3-i+int(extra_on_first), i)
            right = derivative(3, i+int(not extra_on_first), 3-i)
            for word, value in multiply(left, right).items():
                add(result, word, (-1)**i*comb(3, i)*value)
        representatives.append(dict(result))

    letters = sorted({letter for poly in representatives for word in poly for trace in word for letter in trace})
    indices = {letter: i for i, letter in enumerate(letters)}
    # Authenticate and compare the complete native splitting rule on every
    # letter actually occurring in these explicit representatives.
    path = ROOT / "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py"
    native_hash = sha256(path.read_bytes()).hexdigest()
    assert native_hash == "0b3561e55f22d5135f2a04ba2996f1652e92af135556a7388fd423974072c8c5"
    spec = importlib.util.spec_from_file_location("native_relative_letters", path)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    for a, b, t in letters:
        literal = Counter((value, (left[0], left[1], len(left[2])), (right[0], right[1], len(right[2])))
                          for value, left, right in native.Q_letter((a, b, tuple(range(t)))))
        assert literal == Counter(independent.native_splits((a, b, t)))

    rows, diagonals = [], []
    for poly in representatives:
        q0 = Counter()
        diagonal = Counter()
        for word, coefficient in poly.items():
            assert sum(len(trace) for trace in word) == 5
            assert tuple(sum(letter[i] for trace in word for letter in trace) for i in range(3)) == (6, 5, 1)
            first = production.differential(word, 0)
            second = independent.derivative(word)
            assert first == second
            for new, value in first.items():
                add(q0, new, coefficient*value)
            first_cartan = production.cartan(word, indices, 0)
            second_cartan = independent.diagonal(word, indices)
            assert first_cartan == {mask*(2*len(letters)+1)+even+1: value
                                    for (mask, even), value in second_cartan.items()}
            for monomial, value in second_cartan.items():
                add(diagonal, monomial, coefficient*value)
        raised = letter_operation(poly, lambda letter: ((letter[0]+1, letter[1]-1, letter[2]), letter[0]+1)
                                  if letter[1] else (letter, 0))
        assert not q0 and not raised
        rows.append(dict(trace_monomials=len(poly), classical_residual_terms=len(q0),
                         dotted_raising_terms=len(raised), cartan_monomials=len(diagonal)))
        diagonals.append(dict(diagonal))
    all_monomials = sorted(set().union(*diagonals))
    first = next((key for key in all_monomials if diagonals[0].get(key, 0)), None)
    second = next((key for key in all_monomials if first is not None and
                   diagonals[0][first]*diagonals[1].get(key, 0)-diagonals[1].get(first, 0)*diagonals[0].get(key, 0)), None)
    if second is None:
        minor = None
    else:
        matrix = [[poly.get(key, 0) for poly in diagonals] for key in (first, second)]
        value = matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]
        minor = dict(monomials=[[str(mask), even] for mask, even in (first, second)],
                     matrix=matrix, determinant=value)
    return dict(schema="su3-explicit-length-five-closed-classes-v1", weight=[6, 5, 1, 0, 0], length=5,
                registration_sha256=sha256((PACKAGE/"closed_classes_registration.json").read_bytes()).hexdigest(),
                prior_inputs=manifest, native_letter_sha256=native_hash, letters=letters, checks=rows,
                status="two_independent_closed_classes" if minor else "independence_not_established",
                cartan_minor=minor,
                representatives=[[[word, value] for word, value in sorted(poly.items())] for poly in representatives],
                cartan_polynomials=[[[str(mask), even, value] for (mask, even), value in sorted(poly.items())] for poly in diagonals],
                score_change=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate()
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({key: result[key] for key in ("weight", "length", "checks", "status", "cartan_minor", "score_change")}))
    if result["status"] != "two_independent_closed_classes":
        raise SystemExit(1)
