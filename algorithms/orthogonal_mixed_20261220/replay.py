"""Third-page orthogonal endpoints. Run with assertions and the native runtime."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import factorial, prod
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'orthogonal_descent_20261219'))
import upper
import moments
import cartan_rank
import audit
from orthogonal_glueball_first_pair import PLUS, MINUS, PHI
from rank_four_lowered_replay import derivative, Q1d_multi
from mixed_incoming import so_canon


class Colour(audit.Native):
    """Use the original skew completeness tensor for both parities of N."""
    def __init__(self, N):
        super().__init__()
        self.N = N
        self.values = {(): (N, 0)}

    def _change(self, w, mixed):
        i, j = w[:2]
        if i == j:
            return 0, 0
        jet = (0, 0, tuple(sorted((i, j))))
        tr = (jet,) + tuple(PHI[k] for k in w[2:])
        if mixed:
            tr += (PLUS, MINUS)
        self.calls += 1
        total = 0
        for rows, c in Q1d_multi((tr,), self.N, 'SO_odd').items():
            total += c * prod(self.evaluate(row)[0] for row in rows)
        return (total if i > j else -total), 0


def compose(table, m, order):
    # Extract C^3 D^m exp(A) without using the series recurrence.
    @cache
    def terms(columns, degree):
        if not columns:
            return int(degree == 0)
        return sum(table[j][columns[0]] * terms(columns[1:], degree-j)
                   for j in range(int(columns[0] == 0), degree+1))
    return sum(F(terms((0,)*n + (2,)*3 + (3,)*m, order),
                 4*factorial(m)*factorial(n)) for n in range(order+1))


def pure(N, exponents):
    native = Colour(N)
    count = sum(native.lift(n, mixed, 0)
                for n in range(1, 4) for mixed in (True, False))
    tbl = audit.logs(native)
    rows = []
    for p in exponents:
        result = upper.result(N, p)
        assert result['rows'] == [2, 3] and result['columns'] == [0, 2]
        assert p+5 <= N < p+7
        bound = cartan_rank.report(N, p, 2)
        assert bound['lower'] == bound['upper']
        # Moment calculation from direct sorted native Q1 on every multiset.
        m = p - 6
        raw = compose(tbl, m, 3)
        marked = compose(tbl, m+1, 2)
        multiplier = F((2*N-3*p-10)*(m+1), 2)
        value = -8640 * (raw + multiplier*marked)
        # Independent exchange recurrence, followed by series exponentiation.
        alternate = moments.extracted(N, p, 3)
        for i, row in enumerate(tbl):
            for j in (0, 2, 3):
                assert row[j] == F(alternate['table'][i][j])
        assert [raw, marked, multiplier, value] == [
            F(alternate[k]) for k in ('raw', 'marked', 'marked_factor', 'd3')]
        # Compare the full ordered elimination including its lower-grade row.
        u, v = map(F, result['native_relation_weights'])
        assert u/v == multiplier * 60
        assert value == -1/(4*v) == F(result['coefficient_for_unit_leading_row'])
        assert value != 0
        rows.append(dict(upper=result, grade_two=bound, raw=str(raw),
                         marked=str(marked), ratio=str(u/v), d3=str(value)))
    return dict(N=N, words=count, actions=native.calls,
                moments=[[str(row[j]) for j in (0, 2, 3)] for row in tbl],
                rows=rows)


def canonical(rows):
    sign, word = so_canon(rows)
    assert sign != 0
    return Counter({word: sign})


def shear(expr, spin):
    out = Counter()
    for word, c in expr.items():
        for new, n in derivative(word, spin, 0).items():
            out[new] += c*n
    return Counter({w: c for w, c in out.items() if c})


def scaled(c, expr):
    return Counter({w: c*a for w, a in expr.items()})


def coordinates(expr, basis):
    result = []
    rest = expr.copy()
    for e in basis:
        (w, s), = e.items()
        result.append(rest[w]*s)
        rest.subtract(scaled(result[-1], e))
    assert not any(rest.values())
    return result


def mixed(values):
    S = ((PLUS, MINUS),)
    A = PHI[0]
    single = []
    for N, p in ((11, 6), (13, 7)):
        image = shear(canonical(S*p), 1)
        target = canonical(S*(p-1) + ((PLUS, A),))
        assert image == scaled(-p, target)
        single.append(dict(N=N, p=p, j=6*p-1, shear=-p,
                           d3=p*values[N, p]))
    basis = [canonical(S*7 + ((A, A),)),
             canonical(S*6 + ((MINUS, A), (PLUS, A))),
             canonical(S*6 + ((PLUS, MINUS, A, A),))]
    lifted = shear(shear(canonical(S*8), 1), 0)
    assert shear(shear(canonical(S*8), 0), 1) == scaled(-1, lifted)
    cols = [[1, -2, -18], coordinates(canonical(S*7 + ((A, A),)), basis),
            coordinates(lifted, basis)]
    assert cols[1:] == [[1, 0, 0], [-8, -56, 0]]
    from flint import fmpz_mat
    determinant = int(fmpz_mat(cols).det())
    assert determinant == 1008
    columns = [cols[0], [v*values[13, 7] for v in cols[1]],
               [v*values[13, 8] for v in cols[2]]]
    det = int(fmpz_mat(columns).det())
    assert det == determinant*values[13, 7]*values[13, 8]
    return dict(one_scalar=single, quadratic=dict(N=13, j=46,
                columns=columns, determinant=det, third_rank=2))


def main():
    data = [pure(N, exponents) for N, exponents in
            ((11, (6,)), (12, (7,)), (13, (7, 8)), (14, (8,)))]
    values = {(a['N'], r['upper']['p']): int(r['d3'])
              for a in data for r in a['rows']}
    result = dict(pure=data, **mixed(values))
    artifact = json.dumps(result, sort_keys=True, indent=2)+'\n'
    path = HERE/'results.json'
    if sys.argv[1:] == ['--write']:
        path.write_text(artifact)
    else:
        assert not sys.argv[1:] and path.read_text() == artifact
    print(artifact, end='')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
