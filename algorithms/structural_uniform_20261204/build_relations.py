"""Generate every finite relation over Q[p] and prove uniform descent."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import json
import time

from normalized_coefficients import NormalizedCoefficients, P, encoded
from dressed_relations import core_specs
from cartan import quotient_basis, PURE
from flint import fmpq, fmpq_poly
from orthogonal_glueball_first_pair import PHI, GHOSTS
from orthogonal_glueball_second_pair import S
from mixed_incoming import so_canon

HERE = Path(__file__).resolve().parent


def in_power(coefficients):
    result = fmpq_poly([])
    for c in reversed(coefficients):
        result = result * (P+5) + fmpq_poly([fmpq(c)])
    return result


def determinant(matrix):
    return (matrix[0][0]*(matrix[1][1]*matrix[2][2]-matrix[1][2]*matrix[2][1])
            - matrix[0][1]*(matrix[1][0]*matrix[2][2]-matrix[1][2]*matrix[2][0])
            + matrix[0][2]*(matrix[1][0]*matrix[2][1]-matrix[1][1]*matrix[2][0]))


def adjugate(matrix):
    out = []
    for i in range(3):
        row = []
        for j in range(3):
            # Transposed cofactor.
            a = [u for u in range(3) if u != j]
            b = [v for v in range(3) if v != i]
            row.append((-1)**(i+j)*(matrix[a[0]][b[0]]*matrix[a[1]][b[1]]
                                    -matrix[a[0]][b[1]]*matrix[a[1]][b[0]]))
        out.append(row)
    return out


def build(output):
    started = time.monotonic()
    dual_path = HERE/'symbolic-dual.json'
    dual = json.loads(dual_path.read_text())
    assert dual['status'] == 'passed'
    basis = quotient_basis((4,4,2,2,2))
    assert len(basis) == 257
    words = []
    alphabet = PHI+GHOSTS
    for row in dual['second_adjoint']:
        core = tuple(tuple((a,b,tuple(indices)) for a,b,indices in trace)
                     for trace in row['core'])
        spectators = 6 + row['spectator_exponent'][1]
        sign, word = so_canon(core+(S,)*spectators)
        assert sign == 1
        encoded_word = tuple(tuple(alphabet.index(letter) for letter in trace) for trace in word)
        words.append((encoded_word,in_power(row['coefficients_in_N'])))
    rows, scores, maxima = [], [], []
    for i,spec in enumerate(core_specs()):
        evaluator = NormalizedCoefficients(spec)
        values = [evaluator.coefficient(word,6,'ordered') for word in basis]
        score = sum((evaluator.coefficient(word,6,'raw')*value for word,value in words),fmpq_poly([]))
        assert max(x.degree() for x in values) <= 3
        assert score.degree() <= 4
        rows.append(values);scores.append(score)
        maxima.append(evaluator.maximum_bulk)
        evaluator.clear()
        print(json.dumps({'row':i,'ordered_degree':max(x.degree() for x in values),
                          'score':str(score)}),flush=True)
    selected = [1,9,18]
    small = [[rows[i][j] for j in range(3)] for i in selected]
    det = determinant(small)
    assert det == 3*(P-5)
    adj = adjugate(small)
    checks = 0
    for i,row in enumerate(rows):
        weights = [sum((row[j]*adj[j][k] for j in range(3)),fmpq_poly([])) for k in range(3)]
        for column in range(len(basis)):
            assert det*row[column] == sum((weights[k]*rows[index][column] for k,index in enumerate(selected)),fmpq_poly([]))
            checks += 1
        assert det*scores[i] == sum((weights[k]*scores[index] for k,index in enumerate(selected)),fmpq_poly([]))
    functional = [48*(5*P**2-31*P+24),48*(17-3*P),48*(3*P-16)]
    assert all(sum((rows[i][j]*functional[j] for j in range(3)),fmpq_poly([])) == scores[i]
               for i in range(56))
    expected_scores = [144*(P-5)*(P-4),192*(P-5),fmpq_poly([-48])]
    assert [scores[i] for i in selected] == expected_scores
    record = {'status':'passed','arithmetic':'Exact Q[p], ascending rational coefficient lists; no interpolation.',
              'family':'Every integer p>=6, SO(p+5)',
              'complete_ordered_basis_at_p6':basis,
              'basis_rule':'Append p-6 copies of native ordered PURE=(1,1,0,0,0), then use unchanged native ordering.',
              'ordered_normalization':'(p-6)!/2^(p-6)',
              'score_normalization':'(p-6)!/(-2)^(p-6)',
              'all_56_ordered_rows':[[encoded(c) for c in row] for row in rows],
              'all_56_second_scores':[encoded(c) for c in scores],
              'selected_rows':selected,'selected_columns':[0,1,2],
              'minor_determinant':encoded(det),'minor_factorization':'3*(p-5)>0 for every integer p>=6',
              'rank':3,'all_row_span_coordinate_identities':checks,
              'all_score_span_identities':56,
              'normalized_complete_dual_functional': [encoded(c) for c in functional],
              'physical_functional_phase':'Multiply the displayed ordered-coordinate functional by (-1)^(p-6).',
              'maximum_ordered_degree':max(c.degree() for row in rows for c in row),
              'maximum_score_degree':max(c.degree() for c in scores),
              'maximum_extracted_local_bulk_degree':max(maxima),
              'symbolic_dual_sha256':sha256(dual_path.read_bytes()).hexdigest(),
              'code_sha256':{name:sha256((HERE/name).read_bytes()).hexdigest()
                            for name in ['normalized_coefficients.py','build_relations.py']},
              'wall_seconds':time.monotonic()-started}
    output.write_text(json.dumps(record,separators=(',',':'))+'\n')
    print(json.dumps({'status':'passed','rank':3,'identities':checks+56,'seconds':record['wall_seconds']}),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=HERE/'symbolic-relations.json')
    build(parser.parse_args().out)
