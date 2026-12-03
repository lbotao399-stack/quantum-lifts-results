"""Construct and solve the finite correction, including every lower ambiguity.

Inputs are *fresh outputs* of the native first-image and lower-adjoint
builders.  This module does not read archived correction rows, row indices,
kernel bases, character dimensions, coefficient vectors or expected answers.
"""
from fractions import Fraction
from pathlib import Path
import argparse
import json
import resource
import sys
import time


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(reduced.ncols()) if reduced[i, j]) for i in range(rank)]


def run(drivers, dual, first, out, maximum_candidates=640, probe_count=100):
    sys.path.insert(0, str(Path(drivers).resolve()))
    from flint import fmpq_mat
    from orthogonal_glueball_cartan_basis import matrix as cartan_change
    from orthogonal_glueball_second_sources import Relation, evaluate, specs
    from orthogonal_glueball_relation_span import (
        relation_dimension, probes, specification, evaluate_relation, quotient_functional)
    from terminal_commutators import words
    started, cpu = time.monotonic(), time.process_time()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    colours, power = dual['colours'], dual['power']
    basis = words((power-2, power-2, 2, 2, 2))
    change = cartan_change(power)
    assert change.nrows() == change.ncols() == len(basis)
    assert change.rank() == len(basis)
    rows = []
    for i, spec in enumerate(specs(power)):
        rel = Relation(power, spec)
        eligible = rel.pf_degree > colours
        rel.clear()
        if not eligible:
            continue
        row = evaluate((spec, dual['scores'], colours, power))
        rows.append(row)
        print('Generated finite correction recipe', i, 'of native path inventory', flush=True)
    assert rows
    coordinates = fmpq_mat([row['cartan'] for row in rows])
    scores = fmpq_mat([[row['second_score']] for row in rows])
    first_trace = fmpq_mat([[str(v) for v in first]])
    first_cartan = first_trace * change
    selected = pivot_columns(coordinates.transpose())
    columns = pivot_columns(coordinates)
    minor = fmpq_mat([[coordinates[i,j] for j in columns] for i in selected])
    weights = minor.transpose().solve(fmpq_mat([[first_cartan[0,j]] for j in columns]))
    correction_weights = [Fraction() for _ in rows]
    for k, i in enumerate(selected):
        correction_weights[i] = Fraction(str(weights[k,0]))
    correction = fmpq_mat([[str(x) for x in correction_weights]])
    assert correction * coordinates == first_cartan
    # This independently rebuilds the *ordered-quotient* rows used in the
    # correction, then verifies all quotient coordinates, not just Cartan probes.
    ordered_rows = []
    for i in selected:
        relation = Relation(power, rows[i]['spec'])
        row = [str(relation.commuting_coefficient(word)) for word in basis]
        assert fmpq_mat([row]) * change == fmpq_mat([rows[i]['cartan']])
        ordered_rows.append(row)
        relation.clear()
    weighted_ordered = weights.transpose() * fmpq_mat(ordered_rows)
    assert weighted_ordered == first_trace
    finite_pairing = (correction * scores)[0,0]
    # Retain an explicit basis of every homogeneous choice in this recipe
    # presentation.  A separate character-complete test below handles relations
    # beyond this convenient recipe presentation.
    reduced, rank = coordinates.transpose().rref()
    homogeneous = []
    free = [j for j in range(len(rows)) if j not in selected]
    for j in free:
        vector = [Fraction() for _ in rows]
        vector[j] = 1
        for k, i in enumerate(selected):
            vector[i] = -Fraction(str(reduced[k,j]))
        v = fmpq_mat([[str(x) for x in vector]])
        assert v * coordinates == fmpq_mat(1, coordinates.ncols())
        assert v * scores == fmpq_mat(1, 1)
        homogeneous.append([str(x) for x in vector])

    case = {'dual': dual, 'rows': rows}
    functional, adjustment = quotient_functional(case)
    dimension = relation_dimension(colours, power, 2)
    lower = [relation_dimension(colours, power, grade, False) for grade in (0,1)]
    assert lower == [0,0]
    ordered_probes = probes(power, dual['scores'], probe_count)
    independent = []
    independent_values = []
    checked = 0
    for index in range(maximum_candidates):
        spec = specification(index, power, colours)
        values, residual = evaluate_relation(spec, power, colours, ordered_probes, functional)
        assert not Fraction(residual), (index, residual)
        checked += 1
        if fmpq_mat(independent_values + [values]).rank() > len(independent_values):
            independent_values.append(values)
            independent.append({'candidate_index': index, 'spec': spec,
                                'probe_values': values, 'corrected_dual_residual': residual})
            print('Independent full relations', len(independent_values), 'of character dimension', dimension, flush=True)
        if len(independent_values) == dimension:
            break
    assert len(independent_values) == dimension
    minor_columns = pivot_columns(fmpq_mat(independent_values))
    full_minor = fmpq_mat([[row[j] for j in minor_columns] for row in independent_values]).det()
    assert full_minor
    payload = {
        'colours': colours, 'power': power,
        'complete_stable_quotient_dimension': len(basis),
        'generated_path_recipe_count': len(rows), 'generated_rows': rows,
        'commuting_relation_rank': rank, 'selected_rows': selected,
        'selected_columns': columns, 'selected_minor_determinant': str(minor.det()),
        'correction_weights': [str(x) for x in correction_weights],
        'full_first_trace': [str(x) for x in first],
        'full_first_cartan': [str(first_cartan[0,j]) for j in range(first_cartan.ncols())],
        'selected_ordered_quotient_rows': ordered_rows,
        'finite_correction_pairing': str(finite_pairing),
        'homogeneous_recipe_kernel': homogeneous,
        'all_homogeneous_recipe_pairings_zero': True,
        'corrected_dual_commuting_adjustment': adjustment,
        'lower_full_weight_relation_dimensions': lower,
        'character_complete_relation_dimension': dimension,
        'ordered_relation_probes': ordered_probes,
        'independent_full_relations': independent,
        'independent_minor_columns': minor_columns,
        'independent_minor_determinant': str(full_minor),
        'candidate_recipes_examined': checked,
        'complete': True,
        'wall_seconds': time.monotonic()-started,
        'cpu_seconds': time.process_time()-cpu,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'input_scope': 'Fresh native first image and generated lower dual, mathematical recipe and character algorithms; no answer rows or corrections.',
        'homogeneous_scope': 'The corrected second dual annihilates the character-complete balanced-dotted, SL3-singlet relation space before dotted-singlet restriction.'}
    out.write_text(json.dumps(payload, indent=2) + '\n')
    return payload


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drivers', type=Path, required=True)
    parser.add_argument('--dual', type=Path, required=True)
    parser.add_argument('--first', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    dual = json.loads(args.dual.read_text())
    first = json.loads(args.first.read_text())['colours'][str(dual['colours'])]['complete_first_trace']
    result = run(args.drivers, dual, first, args.out)
    print('Solved finite correction:', result['finite_correction_pairing'], flush=True)
