"""Three adapters preserving the public calculations' native conventions.

Imports consume completed fresh replays, not partial or merely archived data.
No production polynomial map is modified by changing its presentation.
"""
from fractions import Fraction
from pathlib import Path
import argparse
import json
import pickle
import sys

from format import bind, file_digest, read, sparse, write


def base(group, scope, axes, shift, conventions, replay):
    return dict(schema_version=1, field='Q', group=group, scope=scope,
                grading_axes=axes, differential_degree=shift,
                conventions=conventions, reconstruction=replay,
                spaces=[], maps=[], minors=[], quotients=[], ambient_maps=[],
                cycles=[], duals=[], relations=[], basis_proofs=[],
                inputs=[])


def pin(package, path, role):
    package['inputs'].append(dict(name=Path(path).name, role=role,
                                  sha256=file_digest(path)))


def su3(work):
    # A fresh character calculation binds completeness to gauge invariants,
    # independently of the number of rows imported from a basis file.
    native_directory=Path(__file__).resolve().parents[1]/'su3_generator_20261124'
    sys.path.insert(0,str(native_directory))
    from characters import singlets
    receipt = read(work/'receipt.json')
    assert receipt['clean_source_rebuild']
    assert receipt['all_finite_relations_reconstructed']
    assert receipt['all_native_polynomial_maps_reconstructed']
    assert receipt['independent_full_polynomial_residual_verified']
    directory = work/'certificate'
    for name, expected in receipt['bit_identical_core_artifacts'].items():
        assert file_digest(directory/name) == expected, name
    p = base('SU3', 'Complete length 6,7,8 classical cochains in the public SU3 generator charge block; the proper-factor census is not newly reconstructed.',
             ['native_length'], [1],
             {'source': 'algorithms/su3_generator_20261124',
              'letters': 'native divided Taylor jets (a,b,mask)',
              'trace': 'defining three-dimensional trace',
              'differential': 'existing Q_letter; no rescaling',
              'theta': [3,0,0], 'n': [4,4], 'dotted_spin': 0,
              'charge_conjugation': -1}, receipt)
    b, f, m, g = [read(directory/name) for name in
                   ['basis.json.gz','frames.json.gz','maps.json.gz','generator.json.gz']]
    for name in ['basis.json.gz','frames.json.gz','maps.json.gz','generator.json.gz','summary.json']:
        pin(p, directory/name, 'fresh exact native payload')
    p['word_dictionary'] = {'letters': b['letters'], 'words': b['words']}
    p['character_dimensions']={f'L{length}':singlets(length,3)['dotted_singlets'] for length in (6,7,8)}
    p['ambient_character_dimensions']={f'L{length}':singlets(length,length)['dotted_singlets'] for length in (6,7,8)}
    coordinates = {}
    for length in (6,7,8):
        key = str(length)
        chosen, values, offset = [], [None]*len(b['cochains'][key]), 0
        for index, block in enumerate(f[key]):
            selected = [block['indices'][j] for j in block['basis_rows']]
            chosen.extend(selected)
            for i, row in zip(block['indices'], block['coordinates']):
                values[i] = [[offset+j,n,d] for j,n,d in row]
            p['minors'].append(dict(id=f'length{length}-block{index}',
                field='Fp', prime=block['prime'], matrix=block['minor'],
                rank=len(selected), determinant=str(block['determinant_mod_prime']),
                row_recipes=selected, columns=block['columns'],
                reconstruction='every native frame entry reconstructed by clean source replay'))
            offset += len(selected)
        assert all(v is not None for v in values)
        space = dict(id=f'L{length}', dimension=len(chosen), grade=[length],
                     basis=[{'formal_index': i, 'native_trace_polynomial': b['cochains'][key][i]} for i in chosen],
                     complete_dimension=p['character_dimensions'][f'L{length}'])
        assert len(chosen)==space['complete_dimension']
        assert len(values)==p['ambient_character_dimensions'][space['id']]
        p['spaces'].append(space)
        p['quotients'].append(dict(space=space['id'], ambient_dimension=len(values),
                    ambient_basis=b['cochains'][key], basis_indices=chosen,
                    coordinates=values, relations='ambient vector minus its full finite coordinates'))
        p['basis_proofs'].append(dict(kind='partitioned_evaluation_frames', space=space['id'],
                    formal_blocks=[block['indices'] for block in f[key]],
                    minors=[f'length{length}-block{i}' for i in range(len(f[key]))],
                    character_dimension=p['character_dimensions'][space['id']]))
        coordinates[length] = values
    for length, rank in ((6,825),(7,1037)):
        data = m[str(length)]
        assert data['source_basis'] == next(q for q in p['quotients'] if q['space']==f'L{length}')['basis_indices']
        assert data['target_basis'] == next(q for q in p['quotients'] if q['space']==f'L{length+1}')['basis_indices']
        p['maps'].append(dict(id=f'Q0-{length}', source=f'L{length}', target=f'L{length+1}',
                             rows=data['finite'], rank=rank, rank_method='rational_elimination'))
        p['ambient_maps'].append(dict(map=f'Q0-{length}', rows=data['stable']))
    p['cycles'].append(dict(id='published-fortuitous-representative',space='L7',
                           coefficients=g['representative'],outgoing='Q0-7'))
    p['duals'].append(dict(id='published-full-dual',space='L7',coefficients=g['dual'],
                          annihilates=['Q0-6'],pairings={'published-fortuitous-representative':'1'}))
    p['relations'].append(dict(kind='finite_relation_witness', source='L7',target='L8',
                              witness=read(directory/'closure_relation.json')))
    return bind(p)


def so11(work):
    from flint import fmpq_mat, nmod_mat
    receipt = read(work/'FULL_REPLAY_RECEIPT.json')
    assert receipt['passed'] and receipt['fresh_predecessor_circuits']==21
    assert receipt['fresh_terminal_circuits']==3 and receipt['all21_source_Q0_projection_comparisons']
    r = read(work/'complete_scalar_relation_quotient.json')
    c = read(work/'character_completeness.json')
    p = base('SO11', 'Complete scalar-(5,5,5) relation-ideal complex at j=30, lengths14 and15. This is not the post-return full j=36 singlet complex.',
             ['native_length'], [1],
             {'source': 'algorithms/fortuitous_duals_20261123/so11',
              'letters': 'A,B,C antisymmetric scalars and native matter jet',
              'trace': 'defining eleven-dimensional trace',
              'differential': 'Q0 psi_BC = BC-CB; existing extremal projector',
              'scalar_highest_weight':r['scalar_highest_weight'],
              'Taylor_diagram':r['Taylor_diagram']},receipt)
    for name in ['FULL_REPLAY_RECEIPT.json','complete_scalar_relation_quotient.json','character_completeness.json']:
        pin(p,work/name,'fresh exact native replay')
    source = [dict(kind='projected_Gram_identity', **entry) for entry in r['input_receipts']]
    terminal = [dict(kind='literal_Q0_image',source_index=index) for index in r['terminal_basis_Q0_source_indices']]
    terminal.append(dict(kind='projected_Gram_identity',recipe='Dot cycle-native-projected.json'))
    p['spaces'] = [dict(id='R14',dimension=21,grade=[14],basis=source,complete_dimension=21),
                   dict(id='R15',dimension=17,grade=[15],basis=terminal,complete_dimension=17)]
    p['character_dimensions']={'R14':c['direct_flavour_relation_dimensions']['source'],
                               'R15':c['direct_flavour_relation_dimensions']['terminal']}
    assert p['character_dimensions']=={'R14':c['Taylor_relation_dimensions']['14'],
                                       'R15':c['Taylor_relation_dimensions']['15']}
    for space in p['spaces']:
        degree=str(space['grade'][0])
        assert c['stable_cochain_dimensions'][degree]-c['finite_cochain_dimensions'][degree]==p['character_dimensions'][space['id']]
        space['complete_dimension']=p['character_dimensions'][space['id']]
    denominators={int(read(work/'source_factor5'/f'projected_{entry["index"]}.json')['denominator'])
                  for entry in r['input_receipts']}
    assert len(denominators)==1
    denominator=next(iter(denominators))
    for name, space, matrix, determinant, words in [
          ('source','R14',r['source_basis_probe_matrix'],r['source_minor_mod_prime'],r['source_basis_probe_words']),
          ('terminal','R15',r['terminal_basis_probe_matrix'],r['terminal_minor_mod_prime'],r['terminal_probe_words'])]:
        prime=r['field_for_basis_minors']
        rational_values=[[Fraction(x) for x in row] for row in matrix]
        rational_determinant=int(nmod_mat([[x.numerator*pow(x.denominator,-1,prime)%prime
                                           for x in row] for row in rational_values],prime).det())
        # The old receipt reports determinants of integer NUMERATOR frames.
        # This format carries actual rational basis vectors, with no rescaling.
        assert rational_determinant*pow(denominator,len(matrix),prime)%prime==determinant
        p['minors'].append(dict(id=name,field='Q',prime=r['field_for_basis_minors'],
             matrix=matrix,rank=len(matrix),determinant=str(rational_determinant),
             integer_numerator_determinant=determinant,common_denominator=denominator,
             row_recipes=list(range(len(matrix))),columns=words,
             reconstruction='all Gram circuits, projections and native Q0 images freshly regenerated'))
        p['basis_proofs'].append(dict(kind='evaluation_frame',space=space,minor=name,
                                    character_dimension=len(matrix)))
    terminal_frame = fmpq_mat(r['terminal_basis_probe_matrix'])
    coordinates = fmpq_mat(r['Q0_relation_matrix_on_probes'])*terminal_frame.inv()
    rows = [sparse([coordinates[i,j] for j in range(17)]) for i in range(21)]
    p['maps'].append(dict(id='Q0-relation',source='R14',target='R15',rows=rows,
                         rank=16,rank_method='rational_elimination'))
    p['cycles'].append(dict(id='scalar-Gram-cycle',space='R15',coefficients=[[16,1,1]],outgoing=None))
    # Transport the six-coordinate ambient functional through the FULL frame.
    dual = terminal_frame*fmpq_mat([[x] for x in r['dual_coefficients']])
    p['duals'].append(dict(id='full-scalar-relation-dual',space='R15',
                          coefficients=sparse([dual[i,0] for i in range(17)]),
                          annihilates=['Q0-relation'],pairings={'scalar-Gram-cycle':'1'}))
    p['relations'].append(dict(kind='orthogonal_Gram_ideal',
                exact_character_certificate=c,source_recipe_count=21,
                source_frame=r['source_basis_probe_matrix'],terminal_frame=r['terminal_basis_probe_matrix'],
                native_image_evaluations=r['Q0_relation_matrix_on_probes'],
                ambient_full_dual=r['dual_coefficients'],full_coordinates_checked=r['all_recorded_high_factor_Q0_coordinates_checked']))
    return bind(p)


def g2(inputs, work):
    import numpy as np
    receipt = read(work/'complete-certificate.json')
    assert receipt['all_source_minor_entries_independently_reconstructed']
    assert receipt['all_augmented_minor_entries_independently_reconstructed']
    assert receipt['total_complete_basis_dimension']==13380
    source_receipt = read(work/'reconstruction.json')
    evidence = inputs/'g2_merged_product_evidence'
    hashes = read(evidence/'SHA256SUMS.json')
    for name,expected in hashes.items():
        assert file_digest(evidence/name)==expected, name
    payload = {spin:pickle.loads((evidence/f's{spin}.pkl').read_bytes()) for spin in range(1,10)}
    family = pickle.loads((evidence/'family_s5.pkl').read_bytes())
    p = base('G2','Complete BMN (5,5,5), j=30, spins0 through9; all13380 native cochains.',
             ['native_spin'],[-1],
             {'source':'algorithms/bmn_rank_certificates_20261117',
              'letters':'existing seven BMN letters', 'trace':'defining seven-dimensional G2 trace',
              'differential':'existing QLET; no rescaling',
              'projector':'existing rational extremal projector, shifts1,2,1'},receipt)
    for name in ['complete-certificate.json','reconstruction.json','products-reconstruction.json']:
        pin(p,work/name,'complete fresh native replay')
    p['product_generators'] = []
    for generator in family['generators']:
        p['product_generators'].append({**{k:v for k,v in generator.items() if k!='expr'},
                                      'expr':[[word,int(value)] for word,value in generator['expr'].items()]})
    p['product_recipes'] = [list(product) for product in family['products']]
    ranks = {0:0,10:0,**{spin:len(value['recipes']) for spin,value in payload.items()}}
    products = [0,2,3,8]
    p['character_dimensions']={f's{info["spin"]}':sum(info['degree_dimensions'].values()) for info in receipt['complete_basis']}
    for info in receipt['complete_basis']:
        spin = info['spin']
        outgoing = [{'kind':'rational_projected_recipe','spin':spin,'word':word}
                     for word in payload.get(spin,{}).get('recipes',[])]
        incoming = [{'kind':'literal_Q0_image','source_spin':spin+1,'word':word}
                     for word in payload.get(spin+1,{}).get('recipes',[])]
        closed = []
        if spin==5:
            for index in products:
                row=family['kernel'][index]
                closed.append(dict(kind='rational_projected_integer_product_row',row=index,
                                   coefficients=[[int(i),int(v)] for i,v in zip(row.indices,row.data)]))
        basis = outgoing+incoming+closed
        assert len(basis)==info['dimension']
        p['spaces'].append(dict(id=f's{spin}',dimension=len(basis),grade=[spin],basis=basis,
                               complete_dimension=p['character_dimensions'][f's{spin}']))
        p['basis_proofs'].append(dict(kind='literal_image_decomposition',space=f's{spin}',
                         outgoing_rank=ranks[spin],incoming_rank=ranks[spin+1],
                         closed_representatives=len(closed),character_dimension=info['dimension'],
                         outgoing_minor=f'source{spin}' if spin else None,
                         incoming_minor=f'source{spin+1}' if spin<9 else None,
                         augmented_minor='products5' if spin==5 else None))
        if spin:
            rows = [[[ranks[spin-1]+i,1,1]] for i in range(ranks[spin])]+[[] for _ in range(len(basis)-ranks[spin])]
            p['maps'].append(dict(id=f'Q0-{spin}',source=f's{spin}',target=f's{spin-1}',
                                 rows=rows,rank=ranks[spin],rank_method='distinct_unit_rows'))
    for spin,row in payload.items():
        rebuilt=np.load(work/f's{spin}-rebuilt.npy',allow_pickle=False)
        assert np.array_equal(rebuilt[:,:ranks[spin]],row['minor'])
        p['minors'].append(dict(id=f'source{spin}',field='Fp',prime=row['prime'],
             matrix=rebuilt[:,:ranks[spin]].tolist(),rank=ranks[spin],determinant=str(row['determinant']),
             row_recipes=list(range(ranks[spin])),columns=list(map(int,row['columns'])),
             reconstruction='every entry independently reconstructed from literal projected recipes'))
    records={row['spin']:row for row in source_receipt['records']}
    for spin in (1,3,5,7):
        row=pickle.loads((evidence/f'products_s{spin}.pkl').read_bytes())
        source=np.load(work/f's{spin+1}-rebuilt.npy',allow_pickle=False)
        product=np.load(work/f'products-s{spin}-rebuilt.npy',allow_pickle=False)
        index={column:i for i,column in enumerate(records[spin+1]['selected_columns'])}
        matrix=[]
        for selected in map(int,row['rows']):
            if selected<ranks[spin+1]:
                matrix.append([int(source[selected,index[int(column)]]) for column in row['columns']])
            else:
                matrix.append([int(product[selected-ranks[spin+1],int(column)]) for column in row['columns']])
        assert np.array_equal(matrix,row['minor'])
        p['minors'].append(dict(id=f'products{spin}',field='Fp',prime=1000003,matrix=matrix,
             rank=len(matrix),determinant=str(row['determinant']),row_recipes=list(map(int,row['rows'])),
             columns=list(map(int,row['columns'])),reconstruction='all entries assembled solely from freshly rebuilt sources and products'))
    for index in range(4):
        coordinate=ranks[5]+ranks[6]+index
        p['cycles'].append(dict(id=f'closed-product-{index}',space='s5',coefficients=[[coordinate,1,1]],outgoing='Q0-5'))
        p['duals'].append(dict(id=f'full-product-dual-{index}',space='s5',coefficients=[[coordinate,1,1]],
                          annihilates=['Q0-6'],pairings={f'closed-product-{i}':str(int(i==index)) for i in range(4)}))
    p['relations'].append(dict(kind='faithful_component_quotient',
             realization='G2 derivations of the fixed octonion multiplication tensor inside so7',
             completeness='nonzero literal-image/product minors saturate independently recomputed exact Weyl characters',
             projector_elementary_denominator_bound=receipt['projector_elementary_denominator_bound'],
             identities='all matrix trace and finite-colour identities hold before evaluation; the complete basis has no remaining linear relations',
             exact_nilpotence_letters=receipt['exact_Q0_squared_free_letter_identities'],
             exact_root_commutators=receipt['exact_Q0_flavour_root_commutator_identities']))
    return bind(p)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group',choices=['su3','so11','g2'])
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--inputs',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=g2(args.inputs,args.work) if args.group=='g2' else globals()[args.group](args.work)
    write(args.output,result)
    print(json.dumps(dict(group=result['group'],complete_spaces=len(result['spaces']),
                         complete_maps=len(result['maps']),minors=len(result['minors']),
                         output_sha256=file_digest(args.output))))


if __name__=='__main__':
    main()
