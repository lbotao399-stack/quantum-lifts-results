"""Independent exact covariance check of the direct binary marked coefficient."""
from collections import Counter
import json
from pathlib import Path
import random

import marked_product_audit as direct


def raised(row, root):
    result = Counter()
    for word, coefficient in row.items():
        for target, factor in direct.m.raise_word(word, root).items():
            result[target] += coefficient * factor
    return direct.clean(result)


def main():
    direct.settings()
    here = Path(__file__).resolve().parent
    receipt = json.loads((here/'graviton_factor_receipt.json').read_text())
    factors = [tuple(row['factor']) for row in receipt['rows']]
    rows = list(map(direct.trace_factor, factors))
    rng = random.Random(20261204)
    trials = []
    attempts = 0
    while len(trials) < 12:
        attempts += 1
        if attempts > 500:
            raise RuntimeError('Not enough nonzero binary checks')
        a, b = rng.randrange(len(rows)), rng.randrange(len(rows))
        left, right = rows[a], rows[b]
        correction = direct.marked(left, right)
        if not correction:
            continue
        record = {'A_factor':factors[a], 'B_factor':factors[b],
                  'marked_terms':len(correction), 'roots':[]}
        for root in (1,2,3):
            lhs = raised(correction, root)
            rhs = Counter(direct.marked(raised(left,root),right))
            rhs.update(direct.marked(left,raised(right,root)))
            residual = Counter(lhs)
            for word, coefficient in rhs.items():
                residual[word] -= coefficient
            residual = direct.clean(residual)
            record['roots'].append({'root':root,'lhs_terms':len(lhs),
                                    'rhs_terms':len(direct.clean(rhs)),
                                    'residual_terms':len(residual)})
            assert not residual, record
        trials.append(record)
    # A multitrace input tests the derivative on untouched factors as well.
    a, b, c = (rows[i] for i in (3,23,73))
    left, right = direct.product(a,b),c
    correction = direct.marked(left,right)
    multi = {'A_factors':[factors[3],factors[23]],'B_factor':factors[73],
             'marked_terms':len(correction),'roots':[]}
    for root in (1,2,3):
        lhs = raised(correction,root)
        residual = Counter(lhs)
        for row in (direct.marked(raised(left,root),right),
                    direct.marked(left,raised(right,root))):
            for word,coefficient in row.items():
                residual[word] -= coefficient
        residual = direct.clean(residual)
        multi['roots'].append({'root':root,'lhs_terms':len(lhs),
                               'residual_terms':len(residual)})
        assert not residual,multi
    result={'field':'Q','identity':'E P1(A,B) = P1(EA,B) + P1(A,EB)',
            'binary_nonzero_checks':len(trials),'binary_attempts':attempts,
            'trials':trials,'multitrace_check':multi}
    (here/'binary_covariance_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'binary_nonzero_checks':len(trials),'all_root_residuals':0,
                      'multitrace_marked_terms':len(correction)}))


if __name__ == '__main__':
    main()
