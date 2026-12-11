"""Complete native adjoint domains and exact raw SO19 relation characters.

The default command uses authenticated public character tables, not a new
native action. Actual entering columns can be generated only after complete
raw upper/lower covector supports are supplied. No projector is imported.
"""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
import json
import resource
import time

from first_image_inventory import (FIRST_JETS, canonical_word, compact_digest,
                                   inverse_parents, require, word_from_json)


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
ARCHIVE = ROOT / 'algorithms/so19_first_image_20261208'
TABLE_HASH = 'b307f6c1c7394014c9eacac6bcc3a9df229c792c687cb09b48e7a643111bc797'
REVIEW_HASH = '11eb105f1e9fda5c61b23f632412fcd0d720ff4238e0de98909d943adeca6c2b'
SECOND_JETS = tuple(sorted(
    [(a, 2 - a, ()) for a in range(3)]
    + [(a, 1 - a, (flavour,)) for a in range(2) for flavour in range(3)]
    + [(0, 0, flavour) for flavour in combinations(range(3), 2)]))


@lru_cache(None)
def partitions(total, minimum=1):
    if total == 0:
        return ((),)
    return tuple((first,) + tail for first in range(minimum, total + 1)
                 for tail in partitions(total - first, first))


def centralizer(cycles):
    return prod(length ** count * factorial(count)
                for length, count in Counter(cycles).items())


def letter_weight(letter):
    a, b, theta = letter
    return (a, b, *(theta.count(index) for index in range(3)))


def native_weight(word):
    return tuple(sum(letter_weight(letter)[axis] for trace in word for letter in trace)
                 for axis in range(5))


def target_weight(grade):
    return (10 - grade, 10 - grade, grade, grade, grade)


def validate_first_jet_word(word, grade):
    require(all(letter in FIRST_JETS for trace in word for letter in trace),
            'A raw adjoint support contains a non-first-jet letter')
    require(native_weight(word) == target_weight(grade), 'A raw adjoint support has the wrong full weight')
    require(canonical_word(word) == (1, word), 'A raw adjoint support is not a nonzero native canonical word')


def validate_column(word, grade):
    letters = [letter for trace in word for letter in trace]
    require(native_weight(word) == target_weight(grade), 'An entering column has the wrong full weight')
    require(len(letters) == sum(target_weight(grade)) - 1,
            'An entering column has the wrong native length')
    second = [letter for letter in letters if letter not in FIRST_JETS]
    require(len(second) == 1 and second[0] in SECOND_JETS,
            'An entering column does not have exactly one allowed second jet')
    require(canonical_word(word) == (1, word), 'An entering column is not a nonzero native canonical word')
    return second[0]


def inverse_classical_columns(support):
    """Every cyclic adjacent merge; includes all twelve second-jet types."""
    columns = set()
    for word in support:
        for factor, trace in enumerate(word):
            for cut in range(len(trace)):
                rotated = trace[cut:] + trace[:cut]
                left, right = rotated[:2]
                if set(left[2]) & set(right[2]):
                    continue
                merged = (left[0] + right[0], left[1] + right[1],
                          tuple(sorted(left[2] + right[2])))
                # All disjoint scalar-slot first-jet pairs occur in the native
                # Q0 splitting. Identical dotted odd letters are retained.
                sign, source = canonical_word(word[:factor] + ((merged,) + rotated[2:],)
                                              + word[factor + 1:])
                if sign:
                    columns.add(source)
    return columns


def entering_columns(upper_support, lower_support, grade):
    require(grade in (3, 4), 'Only the two SO19 next-page adjoint identities are declared')
    upper = tuple(word_from_json(word) for word in upper_support)
    lower = tuple(word_from_json(word) for word in lower_support)
    for word in upper:
        validate_first_jet_word(word, grade)
    for word in lower:
        validate_first_jet_word(word, grade - 1)
    classical = inverse_classical_columns(upper)
    quantum = inverse_parents(lower)
    columns = sorted(classical | quantum)
    second_counts = Counter(validate_column(word, grade) for word in columns)
    return {
        'status': 'complete_entering_union_from_declared_raw_supports',
        'grade': grade, 'weight_dotted_first': target_weight(grade),
        'upper_support_sha256': compact_digest(upper),
        'lower_support_sha256': compact_digest(lower),
        'classical_incident_columns': len(classical),
        'quantum_incident_columns': len(quantum),
        'complete_union_count': len(columns), 'columns': columns,
        'second_jet_counts': [[letter, second_counts[letter]] for letter in SECOND_JETS],
        'active_trace_parity_filter_applied': False,
        'ordered_image_filter_applied': False,
        'exact_adjoint_coefficients_checked': False,
        'complete_supports_proved_here': False,
        'scope': 'Complete inverse-incidence union for the supplied supports; support completeness and every native column equality remain separate obligations.',
    }


class RelationCharacters:
    def __init__(self, tables):
        self.tables = tables

    @lru_cache(None)
    def induced(self, weight, marked_second):
        if min(weight) < 0:
            return 0
        length = sum(weight) + marked_second
        denominator = prod(factorial(count) for count in weight)
        choices = []
        for axis, count in enumerate(weight):
            choices.append(tuple((cycles,
                (-1 if axis < 2 and (count - len(cycles)) % 2 else 1)
                * (factorial(count) // centralizer(cycles)))
                for cycles in partitions(count)))
        numerator = 0
        for selected in product(*choices):
            cycles = tuple(sorted(tuple(size for cycle, _ in selected for size in cycle)
                                  + ((1,) if marked_second else ())))
            numerator += prod(value for _, value in selected) * self.tables[length][cycles]
        answer, remainder = divmod(numerator, denominator)
        require(remainder == 0 and answer >= 0, 'A full induced character is not a nonnegative integer')
        return answer

    def first(self, weight):
        # Species permutations preserve their parities; this is exact reuse
        # of an induced-character sum, not a restriction of native vectors.
        normalized = tuple(sorted(weight[:2])) + tuple(sorted(weight[2:]))
        return self.induced(normalized, 0)

    def second(self, weight, by_species=False):
        rows = []
        for letter in SECOND_JETS:
            remaining = tuple(a - b for a, b in zip(weight, letter_weight(letter)))
            normalized = tuple(sorted(remaining[:2])) + tuple(sorted(remaining[2:]))
            rows.append((letter, self.induced(normalized, 1)))
        return rows if by_species else sum(value for _, value in rows)

    def weyl(self, weight, second):
        calculate = self.second if second else self.first
        rows, scalar_total, joint_total = [], 0, 0
        for dotted_shift in (0, 1):
            for permutation in permutations((2, 1, 0)):
                parity = sum(permutation[i] < permutation[j]
                             for i in range(3) for j in range(i + 1, 3))
                sign = (-1) ** (parity + dotted_shift)
                shifted = (weight[0] + dotted_shift, weight[1] - dotted_shift,
                           *(weight[axis + 2] + (2, 1, 0)[axis] - permutation[axis]
                             for axis in range(3)))
                value = calculate(shifted)
                rows.append({'weight': shifted, 'sign': sign, 'raw_relation_dimension': value})
                joint_total += sign * value
                if not dotted_shift:
                    scalar_total += sign * value
        require(scalar_total >= 0 and joint_total >= 0, 'An exact invariant multiplicity is negative')
        return {'scalar_singlet_balanced_dotted_dimension': scalar_total,
                'full_spin_flavour_singlet_dimension': joint_total,
                'all_twelve_Weyl_terms': rows}


def inventory():
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    raw = (ARCHIVE / 'complete-taylor-inventory.json').read_bytes()
    require(sha256(raw).hexdigest() == TABLE_HASH, 'The accepted complete raw character inventory changed')
    review_bytes = (ARCHIVE / 'independent-review.json').read_bytes()
    require(sha256(review_bytes).hexdigest() == REVIEW_HASH, 'The independent character-table review changed')
    review, archived = json.loads(review_bytes), json.loads(raw)
    require(review['passed'] is True and review['inputs']['complete-taylor-inventory.json'] == TABLE_HASH,
            'The complete character tables are not authenticated by their accepted review')
    tables = {}
    for entry in archived['completed_lengths']:
        encoded = entry['exact_character_table']
        require(sha256(json.dumps(encoded, separators=(',', ':')).encode()).hexdigest()
                == entry['exact_character_table_sha256'], 'An exact character table hash differs')
        table = {tuple(cycles): value for cycles, value in encoded}
        require(set(table) == set(partitions(entry['length'])), 'A raw character table omits a cycle type')
        tables[entry['length']] = table
    characters = RelationCharacters(tables)
    weight = target_weight(4)
    first, second = characters.weyl(weight, False), characters.weyl(weight, True)
    passed = (first['full_spin_flavour_singlet_dimension'] == 81
              and second['full_spin_flavour_singlet_dimension'] == 195)
    return {
        'schema': 'so19-native-next-page-domain-inventory-v1',
        'status': 'exact_domain_inventory' if passed else 'failed_inherited_character_crosscheck',
        'passed_inherited_character_crosscheck': passed,
        'colours': 19, 'power': 10, 'source_order': 5,
        'character_table_input_sha256': TABLE_HASH, 'accepted_character_review_sha256': REVIEW_HASH,
        'complete_second_jet_species': SECOND_JETS,
        'grade_four': {
            'weight_dotted_first': weight, 'raw_first_jet_length': 24,
            'raw_excess_one_length': 23,
            'whole_balanced_first_jet_relation_dimension': characters.first(weight),
            'whole_balanced_excess_one_relation_dimension': characters.second(weight),
            'excess_one_relations_by_second_jet': characters.second(weight, True),
            'first_jet_invariant_counts': first, 'excess_one_invariant_counts': second,
            'all_ten_Taylor_types': archived['inventory'],
            'native_classical_relation_rank': None,
            'native_Q0_closed_correction_dimension': None,
            'ordered_recipe_kernel_dimension_is_not_native_kernel_dimension': True,
        },
        'lower_whole_domains': [
            {'grade': grade, 'weight_dotted_first': target_weight(grade),
             'first_jet_length': 20 + grade, 'excess_one_length': 19 + grade,
             'first_jet_relation_dimension': 0, 'excess_one_relation_dimension': 0,
             'first_jet_ghost_requirement': 20 - 2 * grade,
             'first_jet_ghost_capacity': 6 + 2 * (grade),
             'minimum_first_ghosts_in_excess_one_word': 18 - 2 * grade,
             'excess_one_first_ghost_capacity': 6 + 2 * (grade - 1),
             'proof': 'Remove the 20 determinant edges. At most three single first-ghost paths per dotted species remain; other paths contain at most twice their ordinary-edge count in first ghosts. A unique second jet removes at most two dotted slots. Both strict whole-weight deficits exclude all finite relations.'}
            for grade in (3, 2)],
        'actual_entering_columns_generated': False,
        'actual_entering_column_counts': None,
        'column_inventory_interface': 'entering_columns(complete_upper_raw_support, complete_lower_raw_support, grade)',
        'projections_applied': False, 'native_Q0_or_Q1_executed': False,
        'next_page_decision': False,
        'scope': 'Exact induced-character sums and complete native domain rules. Counts are dimensions of finite specialization kernels, not differential ranks or homogeneous cohomology dimensions. Actual entering columns await complete raw dual supports.',
        'processor_nanoseconds': time.process_time_ns() - cpu,
        'elapsed_nanoseconds': time.monotonic_ns() - started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'reviewer_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
        'inverse_incidence_source_sha256': sha256((HERE / 'first_image_inventory.py').read_bytes()).hexdigest(),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--supports', type=Path)
    parser.add_argument('--grade', type=int, choices=(3, 4))
    args = parser.parse_args()
    require(not args.out.exists(), 'Preserve earlier inventory receipts')
    resource.setrlimit(resource.RLIMIT_AS, (536870912, 536870912))
    resource.setrlimit(resource.RLIMIT_CPU, (45, 50))
    if args.supports:
        require(args.grade is not None, 'A supplied dual support needs its grade')
        supports = json.loads(args.supports.read_bytes())
        result = entering_columns(supports['upper_support'], supports['lower_support'], args.grade)
    else:
        result = inventory()
    args.out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ('grade_four', 'columns')}))
