"""Targeted exact corruption rejection, using the actual certificate checks."""
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import time


def run(work):
    import verify
    from independent_cartan import verify_matrix
    from so11_independent_certificate import verify_raising_frame
    work = Path(work)
    packet = json.loads((work / 'certificate.json').read_text())
    source = json.loads((work / 'source.json').read_text())
    relations = json.loads((work / 'relations.json').read_text())
    basis = tuple(tuple(tuple(trace) for trace in word) for word in relations['complete_stable_quotient_basis'])
    records = []

    def reject(name, function):
        started = time.monotonic()
        try:
            function()
        except (AssertionError, ArithmeticError, ValueError) as error:
            records.append({'mutation': name, 'rejected': True,
                            'exception': type(error).__name__, 'wall_seconds': time.monotonic() - started})
        else:
            raise ArithmeticError(('corrupt_certificate_was_accepted', name))

    changed = deepcopy(source)
    changed['projectors'][0]['differential_weights'][0][1] = str(Fraction(changed['projectors'][0]['differential_weights'][0][1]) + 1)
    reject('one_original_source_determinant_weight',
           lambda: verify.verify_scalar_source(changed, packet['power'], packet['colours']))
    frame = deepcopy(packet['source_action']['reconstruction'])
    frame['basis'].pop()
    reject('one_missing_complete_quotient_basis_word', lambda: verify_raising_frame(frame))
    matrix = deepcopy(relations['cartan_change'])
    matrix[0][0] = str(int(matrix[0][0]) + 1)
    reject('one_native_Cartan_entry', lambda: verify_matrix(basis, matrix))
    changed = deepcopy(packet)
    changed['dual']['scores'][0][1] = str(Fraction(changed['dual']['scores'][0][1]) + 1)
    reject('one_raw_second_adjoint_coefficient', lambda: verify.verify_adjoints(changed))
    missing = deepcopy(relations)
    missing['rows'].pop()
    reject('one_missing_finite_SFT_component', lambda: verify.verify_relations(packet, missing, basis))
    changed = deepcopy(packet)
    changed['first_correction']['coefficients'][0] = str(Fraction(changed['first_correction']['coefficients'][0]) + 1)
    reject('one_first_continuation_coefficient', lambda: verify.verify_first_correction(changed, relations))
    changed = deepcopy(packet)
    changed['target_canonical_phase'] *= -1
    reject('original_versus_canonical_S_phase', lambda: verify.verify_projection_terminal(changed))
    result = {'passed': True, 'corruptions_rejected': len(records), 'records': records,
              'certificate_sha256': sha256((work / 'certificate.json').read_bytes()).hexdigest(),
              'original_certificate_modified': False,
              'scope': 'Targeted corruption tests accompany the complete positive independent verification.'}
    (work / 'mutation-checks.json').write_text(json.dumps(result, indent=2) + '\n')
    return result
