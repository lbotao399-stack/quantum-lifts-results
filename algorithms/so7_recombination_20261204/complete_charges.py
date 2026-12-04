#!/usr/bin/env python3
"""Close every length slot at the two physical charge sets."""
from channel import *
sys.path.insert(0, str(RUNTIME / 'cluster-next-v2.nosync/work/so8-protected'))
from q1d_exact import Q1d_multi
from fortuity.full.q1 import pair_rule


def full_rows(weight, length):
    blocks, raw = basis(weight, length)
    return [row for degree in sorted(blocks) for row in blocks[degree]], raw


def entire_kernel(matrix):
    if matrix.nrows() == 0:
        return fmpq_mat([[int(i == j) for j in range(matrix.ncols())]
                        for i in range(matrix.ncols())])
    return kernel(matrix)


def quantum_with_derivatives(row):
    result = Counter()
    for word, coefficient in row.items():
        letters = [letter for trace in word for letter in trace]
        for i, left in enumerate(letters):
            for right in letters[i+1:]:
                if pair_rule(left[2], right[2]):
                    assert left[:2] == right[:2] == (0, 0)
        for target, value in Q1d_multi(word, 7, group='SO_odd').items():
            result[target] += coefficient * value
    result = canonical_expr(result)
    return {word: fmpq(value.numerator, 2 * value.denominator)
            for word, value in result.items()}


def main():
    # These solve all five physical charge equations exactly.  No slot is
    # discarded by declaring the source derivative-free.
    source_weights = [((3-c,3-c,c,c,c), c+5) for c in range(4)]
    target_weights = [(weight, length+1) for weight,length in source_weights]
    sources = {}
    targets = {}
    records = []
    for weight, length in source_weights:
        c = weight[2]
        if c == 3:
            previous, _ = load_sector('source_incoming')
            centre, metric = load_sector('source')
            following, following_metric = load_sector('source_outgoing')
        elif c == 2:
            previous, _ = full_rows(weight, length-1)
            centre, metric = load_sector('target_incoming')
            following, following_metric = load_sector('target')
        else:
            previous, _ = full_rows(weight, length-1)
            centre, _ = full_rows(weight, length)
            following, _ = full_rows(weight, length+1)
            metric, first_receipt = gram(centre, label=f'whole source length {length}')
            following_metric, second_receipt = gram(following, label=f'whole target length {length+1}')
            write(HERE / f'whole_source_{length}.json.gz', {
                'rows': export_rows(centre), 'gram': export_matrix(metric), 'receipt': first_receipt})
            write(HERE / f'whole_target_{length+1}.json.gz', {
                'rows': export_rows(following), 'gram': export_matrix(following_metric), 'receipt': second_receipt})
        incoming = coordinates(centre, [q(row) for row in previous]) if previous else fmpq_mat(len(centre), 0)
        outgoing = coordinates(following, [q(row) for row in centre])
        assert zero(outgoing * incoming)
        source_columns, source_metric = harmonic(metric, stack(
            following_metric * outgoing, incoming.transpose() * metric))
        target_columns, target_metric = harmonic(following_metric, outgoing.transpose() * following_metric)
        assert all(not q(row) for row in following)
        source_record = {'weight': list(weight), 'length': length,
            'previous_dimension': len(previous), 'stable_dimension': len(centre),
            'finite_dimension': metric.rank(), 'cohomology_dimension': source_columns.ncols(),
            'incoming': export_matrix(incoming), 'outgoing': export_matrix(outgoing),
            'harmonic_columns': export_matrix(source_columns), 'harmonic_metric': export_matrix(source_metric)}
        target_record = {'weight': list(weight), 'length': length+1,
            'stable_dimension': len(following), 'finite_dimension': following_metric.rank(),
            'cohomology_dimension': target_columns.ncols(),
            'harmonic_columns': export_matrix(target_columns), 'harmonic_metric': export_matrix(target_metric)}
        sources[length] = (centre, metric, source_columns, source_metric)
        targets[length+1] = (following, following_metric, target_columns, target_metric)
        records.append({'source': source_record, 'target': target_record})
        print('physical slots',length,length+1,'harmonic dimensions',source_columns.ncols(),target_columns.ncols(),flush=True)
    maps = []
    for length, (centre, metric, columns, harmonic_metric) in sorted(sources.items()):
        if length not in targets:
            assert all(not quantum_with_derivatives(row) for row in centre)
            maps.append({'length': length, 'target_absent': True, 'rank': 0})
            continue
        target, target_metric, target_columns, target_harmonic_metric = targets[length]
        first = coordinates(target, [quantum_with_derivatives(row) for row in centre])
        assert zero(target_metric * first * kernel(metric))
        induced_pairing = target_columns.transpose() * target_metric * first * columns
        source_record = next(item['source'] for item in records if item['source']['length'] == length)
        assert zero(target_columns.transpose() * target_metric * first * import_matrix(source_record['incoming']))
        rank = induced_pairing.rank()
        maps.append({'length': length, 'source_harmonic_dimension': columns.ncols(),
                     'target_harmonic_dimension': target_columns.ncols(),
                     'raw_first_quantum': export_matrix(first),
                     'induced_pairing': export_matrix(induced_pairing), 'rank': rank})
        assert rank == (1 if length == 8 else 0)
    write(HERE / 'complete_charges_receipt.json', {
        'passed': True, 'all_nonnegative_source_weight_length_solutions': [[list(w),l] for w,l in source_weights],
        'all_nonnegative_target_weight_length_solutions': [[list(w),l] for w,l in target_weights],
        'slots': records, 'first_quantum_length_blocks': maps,
        'all_active_pairs_are_undifferentiated_matter_fermion_scalar_pairs': True,
        'complete_first_quantum_rank': sum(item['rank'] for item in maps)})


if __name__ == '__main__':
    main()
