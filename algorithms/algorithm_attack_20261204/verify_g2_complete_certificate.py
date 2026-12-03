#!/usr/bin/env python3
"""Close the G2 certificate after full source-entry reconstruction.

All archived products are regenerated through symbolic generators and NumPy
matrix/exterior products. Complete augmented minors are assembled from fresh
source values and fresh products; no archived minor entry is an input to the
assembly. Archived entries are comparison targets only.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import pickle
import resource
import sys
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def array_sha(array):
    import numpy as np
    return hashlib.sha256(np.ascontiguousarray(array, dtype=np.int64).tobytes()).hexdigest()


def save(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--reconstruction', type=Path, required=True)
    parser.add_argument('--products-only', action='store_true')
    args = parser.parse_args()
    started, started_cpu = time.monotonic(), time.process_time()
    root, output = args.inputs.resolve(), args.reconstruction.resolve()
    output.mkdir(parents=True, exist_ok=True)
    sources = json.loads((root/'SOURCE_MANIFEST.json').read_text())
    for name, digest in sources.items():
        assert sha(root/name) == digest, name
    evidence = root/'g2_merged_product_evidence'
    hashes = json.loads((evidence/'SHA256SUMS.json').read_text())
    for name, digest in hashes.items():
        assert sha(evidence/name) == digest, name
    sys.path.insert(0, str(root/'runtime/work/sp3-native.nosync'))
    import g2_bmn_complex_v1 as base
    import numpy as np
    from flint import nmod_mat
    from fortuity.bmn.words import QLET
    from hw_products import Raising
    from sp_graviton_singlets import product_values

    manifest = json.loads((evidence/'frame_manifest.json').read_text())
    prime = manifest['prime']
    weights = tuple(manifest['weights'])
    assert prime == 1000003 and weights == (5,5,5)
    assert all(prime % divisor for divisor in range(2,math.isqrt(prime)+1))

    # Verify Q0^2 on free associative letters, before trace identities. The
    # graded Leibniz rule then proves it on every polynomial and multitrace.
    def free_q(expression):
        result = defaultdict(int)
        for word, coefficient in expression.items():
            sign = 1
            for position, letter in enumerate(word):
                for value, replacement in QLET.get(letter, ()):
                    result[word[:position]+replacement+word[position+1:]] += sign*coefficient*value
                if 3 <= letter <= 5:
                    sign = -sign
        return {word:coefficient for word,coefficient in result.items() if coefficient}
    for letter in range(7):
        assert not free_q(free_q({(letter,):1})), letter

    def free_root(expression, row, column):
        result = defaultdict(int)
        substitutions = {column:(1,row),3+row:(-1,3+column)}
        for word, coefficient in expression.items():
            for position,letter in enumerate(word):
                if letter in substitutions:
                    sign,replacement = substitutions[letter]
                    result[word[:position]+(replacement,)+word[position+1:]] += sign*coefficient
        return {word:coefficient for word,coefficient in result.items() if coefficient}
    for row in range(3):
        for column in range(3):
            if row==column:
                continue
            for letter in range(7):
                assert free_root(free_q({(letter,):1}),row,column) == free_q(free_root({(letter,):1},row,column))

    product_receipt = output/'products-reconstruction.json'
    if args.products_only or not product_receipt.exists():
        closed_generators = set()
        raising_rows = 0
        records = []
        for spin in (1,3,5,7):
            family = pickle.loads((evidence/('family_s%d.pkl'%spin)).read_bytes())
            payload = pickle.loads((evidence/('products_s%d.pkl'%spin)).read_bytes())
            incoming = pickle.loads((evidence/('s%d.pkl'%(spin+1))).read_bytes())
            assert payload['incoming_recipes'] == incoming['recipes']
            for generator in family['generators']:
                key = repr(sorted(generator['expr'].items()))
                if key not in closed_generators:
                    assert not base.native.sp_census.base.action_expr(generator['expr'])
                    closed_generators.add(key)
            kernel = family['kernel']
            raising = Raising(family['generators'], prime)
            for index in range(kernel.shape[0]):
                row = kernel[index]
                for root_index in (1,2):
                    residual = defaultdict(int)
                    for column, coefficient in zip(row.indices, row.data):
                        for word,value in raising.product(family['products'][int(column)],root_index).items():
                            residual[word] += int(coefficient)*value
                    assert not any(value%prime for value in residual.values()), (spin,index,root_index)
                raising_rows += 1
            needed = sorted(set(map(int,kernel.indices)))
            assert int(max(np.diff(kernel.indptr),default=0))*(prime-1)**2 < 2**63
            blocks = []
            for degree, meta in sorted(manifest['frames'][str(spin)].items(), key=lambda x:int(x[0])):
                degree = int(degree)
                frame = base.native.Frame(degree,meta['points'],meta['seed'],prime,k=meta['k'])
                assert frame.ncols == meta['columns']
                raw = product_values(family['generators'],[family['products'][index] for index in needed],frame,degree)
                blocks.append(np.asarray(kernel[:,needed]@raw)%prime)
            values = np.concatenate(blocks,axis=1)
            assert np.array_equal(values,payload['values']), spin
            np.save(output/('products-s%d-rebuilt.npy'%spin),values,allow_pickle=False)
            record = dict(spin=spin,formal_highest_weight_rows=values.shape[0],
                          reconstructed_coordinates=values.size,values_sha256=array_sha(values),
                          family_sha256=hashes['family_s%d.pkl'%spin],
                          certificate_sha256=hashes['products_s%d.pkl'%spin])
            records.append(record)
            print(json.dumps(dict(stage='products',**record)),flush=True)
        product_result = dict(status='all_product_values_freshly_reconstructed',records=records,
                              exact_closed_generators=len(closed_generators),
                              modular_highest_weight_rows=raising_rows,
                              reconstructed_coordinates=sum(row['reconstructed_coordinates'] for row in records),
                              code_sha256=sha(__file__),source_manifest_sha256=sha(root/'SOURCE_MANIFEST.json'),
                              wall_seconds=time.monotonic()-started,cpu_seconds=time.process_time()-started_cpu,
                              peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        save(product_receipt,product_result)
    product_result = json.loads(product_receipt.read_text())
    assert product_result['code_sha256'] == sha(__file__)
    assert product_result['source_manifest_sha256'] == sha(root/'SOURCE_MANIFEST.json')
    if args.products_only:
        return

    source_result = json.loads((output/'reconstruction.json').read_text())
    assert source_result['all_nine_source_minors_reconstructed']
    assert source_result['source_manifest_sha256'] == sha(root/'SOURCE_MANIFEST.json')
    source_rows = {row['spin']:row for row in source_result['records']}
    assert sorted(source_rows) == list(range(1,10))
    sources_rebuilt = {}
    rational_checks = []
    for spin,row in sorted(source_rows.items()):
        payload = pickle.loads((evidence/('s%d.pkl'%spin)).read_bytes())
        rebuilt = np.load(output/('s%d-rebuilt.npy'%spin),allow_pickle=False)
        assert row['input_sha256'] == hashes['s%d.pkl'%spin]
        assert row['reconstructed_matrix_sha256'] == array_sha(rebuilt)
        assert np.array_equal(rebuilt[:,:row['rank']],payload['minor'])
        assert int(nmod_mat(rebuilt[:,:row['rank']].tolist(),prime).det()) == payload['determinant'] != 0
        assert all(sum(map(len,word[1])) <= 15 for word in payload['recipes'])
        for word in payload['recipes']:
            counts=base.native.sp_census.base.count(word)
            assert sum(counts[3:6])+2*counts[6]==spin
            assert (counts[0]+counts[4]+counts[5]+counts[6],
                    counts[1]+counts[3]+counts[5]+counts[6],
                    counts[2]+counts[3]+counts[4]+counts[6])==weights
        sources_rebuilt[spin] = rebuilt
        # Retain the original rational coefficient controls, now alongside full
        # modular source-entry coverage. Q0 and raising vanish exactly over Q.
        coordinates = 0
        images = []
        for word in payload['probe_recipes']:
            projected = base.hw_extremal.project({word:1},(spin,)+weights)
            assert not base.hw_extremal.action(projected,0,1)
            assert not base.hw_extremal.action(projected,1,2)
            image = base.native.sp_census.base.action_expr(projected)
            assert not base.native.sp_census.base.action_expr(image)
            reduced = {word:Fraction(value).numerator*pow(Fraction(value).denominator,-1,prime)%prime
                       for word,value in projected.items() if value}
            assert reduced == base.hw_extremal.project({word:1},(spin,)+weights,prime)
            images.append({word:Fraction(value).numerator*pow(Fraction(value).denominator,-1,prime)%prime
                           for word,value in image.items() if value})
        for probe in payload['probes']:
            meta = manifest['frames'][str(spin-1)][str(probe['degree'])]
            full = base.native.Frame(probe['degree'],meta['points'],meta['seed'],prime,k=meta['k'])
            frame = base.native.Frame(probe['degree'],probe['points'],1,prime,k=probe['k'])
            for letter,(odd,value) in probe['letters'].items():
                assert odd == full.L[letter][0]
                assert np.array_equal(value,full.L[letter][1][:probe['points']])
            frame.L = probe['letters']
            expressions = [{word:value for word,value in image.items()
                            if sum(3<=letter<=5 for trace in word[1] for letter in trace)==probe['degree']}
                           for image in images]
            actual = base.original_evaluate(expressions,frame)
            assert np.array_equal(actual,probe['values'])
            coordinates += actual.size
        rational_checks.append(dict(spin=spin,rational_recipes=len(images),probe_coordinates=coordinates))

    augmented_records = []
    for spin in (1,3,5,7):
        payload = pickle.loads((evidence/('products_s%d.pkl'%spin)).read_bytes())
        values = np.load(output/('products-s%d-rebuilt.npy'%spin),allow_pickle=False)
        old_product = next(row for row in product_result['records'] if row['spin']==spin)
        assert array_sha(values) == old_product['values_sha256']
        incoming_row = source_rows[spin+1]
        incoming_rank = incoming_row['rank']
        column_index = {column:index for index,column in enumerate(incoming_row['selected_columns'])}
        assembled = np.zeros_like(payload['minor'])
        for index,source_index in enumerate(map(int,payload['rows'])):
            if source_index < incoming_rank:
                assembled[index] = sources_rebuilt[spin+1][source_index,
                                      [column_index[int(column)] for column in payload['columns']]]
            else:
                assembled[index] = values[source_index-incoming_rank,payload['columns']]
        assert np.array_equal(assembled,payload['minor'])
        determinant = int(nmod_mat(assembled.tolist(),prime).det())
        assert determinant == payload['determinant'] != 0
        augmented_records.append(dict(spin=spin,rank=len(assembled),minor_determinant=determinant,
                                      reconstructed_entries=assembled.size,minor_sha256=array_sha(assembled),
                                      selected_product_rows=[int(row-incoming_rank) for row in payload['rows'] if row>=incoming_rank]))

    # Fresh exact Weyl-character dimensions, rather than copying dimensions
    # from the frozen result. This uses integer constant terms throughout.
    base.native.configure(prime)
    exact_dimensions = {spin:{int(degree):int(value) for degree,value in
                        base.native.sp_census.base.exact_hw((spin,)+weights,0).items() if value}
                        for spin in range(10)}
    # The native letter grades imply 3*spin <= 2*sum(weights)=30.
    # Spin10 has only five field strengths; its exact invariant character
    # is zero. Therefore spins0..9 exhaust the entire declared column.
    assert not base.native.sp_census.base.exact_hw((10,)+weights,0)
    assert json.loads(json.dumps(exact_dimensions)) == manifest['dimensions']
    ranks = {spin:row['rank'] for spin,row in source_rows.items()}
    ranks.update({0:0,10:0})
    complete_basis = []
    for spin in range(10):
        dimension = sum(exact_dimensions[spin].values())
        cohomology = dimension-ranks[spin]-ranks[spin+1]
        assert cohomology == (4 if spin==5 else 0)
        complete_basis.append(dict(spin=spin,dimension=dimension,degree_dimensions=exact_dimensions[spin],
                                   projected_source_recipes=ranks[spin],
                                   literal_Q0_images_of_next_spin_recipes=ranks[spin+1],
                                   closed_product_representatives=cohomology,
                                   product_rows=[0,2,3,8] if spin==5 else [],
                                   complete_basis_certified=True))
    result = dict(status='complete_G2_source_and_augmented_minor_reconstruction',group='G2',
                  weights=weights,j=30,prime=prime,recipe_commit=source_result['recipe_commit'],
                  source_minor_entries=sum(row['rank']**2 for row in source_rows.values()),
                  supplemental_source_entries=sum(row['rank']*len(row['extra_columns']) for row in source_rows.values()),
                  augmented_minor_entries=sum(row['reconstructed_entries'] for row in augmented_records),
                  product_coordinates=product_result['reconstructed_coordinates'],
                  source_minor_count=9,augmented_minor_count=4,nonzero_determinants=13,
                  all_source_minor_entries_independently_reconstructed=True,
                  all_augmented_minor_entries_independently_reconstructed=True,
                  all_product_values_independently_reconstructed=True,
                  exact_Q0_squared_free_letter_identities=7,
                  exact_Q0_flavour_root_commutator_identities=42,
                  exact_closed_generators=product_result['exact_closed_generators'],
                  modular_highest_weight_product_rows=product_result['modular_highest_weight_rows'],
                  rational_controls=rational_checks,augmented_minors=augmented_records,
                  complete_basis=complete_basis,total_complete_basis_dimension=sum(row['dimension'] for row in complete_basis),
                  native_source_recipe_gradings_checked=sum(row['rank'] for row in source_rows.values()),
                  exact_spin10_character_dimension=0,
                  integral_G2_lie_algebra_controls=base.native.g2_basis()[1],
                  projector_elementary_denominator_bound=255,projector_denominators_invertible_at_prime=True,
                  source_reconstruction_code_sha256=source_result['records'][0]['code_sha256'],
                  completion_code_sha256=sha(__file__),
                  source_manifest_sha256=sha(root/'SOURCE_MANIFEST.json'),
                  payload_hash_manifest_sha256=sha(evidence/'SHA256SUMS.json'),
                  source_reconstruction_receipt_sha256=sha(output/'reconstruction.json'),
                  product_reconstruction_receipt_sha256=sha(product_receipt),
                  wall_seconds=time.monotonic()-started,cpu_seconds=time.process_time()-started_cpu,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  no_new_fortuitous_or_quantum_lift_claim=True,
                  scope='Complete independent reconstruction of the existing G2 (5,5,5) certificate, with an explicit complete rational cochain-basis construction from outgoing source recipes, literal Q0 images, and four projected known-product representatives. No new differential beyond Q0 is evaluated.')
    save(output/'complete-certificate.json',result)
    print(json.dumps({key:value for key,value in result.items() if key not in ('rational_controls','augmented_minors','complete_basis')}),flush=True)


if __name__=='__main__':
    main()
