"""Check the native supercharge square and a polarized fourth trace identity on full trace words."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path
import sys

from fan_action import act
from review_fans import independent_word, parity, test_word


def trace_identity(pieces):
    from su_trace_adapter_v1 import canonical_multi
    odd = [sum(len(l[2]) % 2 == 0 for l in block) % 2 for block in pieces]
    answer = Counter()
    for p in permutations(range(4)):
        seen, cycles = set(), []
        for i in range(4):
            cycle = []
            while i not in seen:
                seen.add(i)
                cycle.append(i)
                i = p[i]
            if cycle:
                cycles.append(cycle)
        traces = tuple(tuple(letter for i in c for letter in pieces[i]) for c in cycles)
        if any(len(t) == 1 for t in traces):
            continue
        sign, word = canonical_multi(traces)
        if sign:
            order = [i for c in cycles for i in c if odd[i]]
            answer[word] += parity(p) * parity(order) * sign
    return {w: c for w, c in answer.items() if c}


def check_relation(word, n):
    letters, = word
    relation = trace_identity((letters[:1], letters[1:2], letters[2:3], letters[3:]))
    polynomial = defaultdict(Counter)
    for w, c in relation.items():
        values, _ = independent_word(w, n)
        for v, coefficients in values.items():
            for k, d in coefficients.items():
                polynomial[v][k] += c*d
    evaluated = {}
    for colours in (3, 4):
        matrix_units = {w: sum(c * colours**k for k, c in p.items()) for w, p in polynomial.items()}
        expected = {w: c for w, c in matrix_units.items() if c}
        actual = act(relation, n, colours)
        if actual != expected or bool(actual) != (colours == 4):
            raise ArithmeticError("Trace identity failed the independent finite-colour action")
        evaluated[colours] = [[w, str(c)] for w, c in sorted(actual.items())]
    return {"identity": [[w, c] for w, c in sorted(relation.items())], "evaluations": evaluated}


def check_square(word, n):
    from su_quantum_integer_v1 import act as lower
    from su_trace_adapter_v1 import differential
    def action(x, j):
        if not j:
            return differential(x)
        return lower(x, j, 3) if j <= 2 else act(x, j, 3)
    total, terms, endpoint = defaultdict(Fraction), [], defaultdict(Fraction)
    for j in range(n+1):
        first = action({word: 1}, j)
        part = action(first, n-j)
        for w, value in part.items():
            total[w] += value
            if j in (0, n):
                endpoint[w] += value
        terms.append(len(part))
    changed = sum(bool(c) for c in endpoint.values())
    if any(total.values()) or not changed:
        raise ArithmeticError("The native square or its sign/normalization control failed")
    return {"nonzero_coordinates_per_composition": terms,
            "coordinates_with_nonzero_summands": len(total), "nonzero_residuals": 0,
            "residuals_after_removing_order_n": changed}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"charge_fibre_discovery_20261205"))
    from pipeline import frame
    manifest = frame(args.repository.resolve())
    import su_quantum_integer_v1
    checks = []
    for n in (4, 5):
        w = test_word(n)
        checks.append({"order": n, "source": w, "square": check_square(w, n), "finite_relation": check_relation(w, n)})
    args.out.write_text(json.dumps({"native_manifest": manifest, "tests": checks}, indent=2)+"\n")
