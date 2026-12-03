"""Verify complete native SU(3) maps, quotients and generated factor coverage.

The separate independent_verify.py and independent_su3_frames.py reconstruct
the decisive polynomial and every complete native minor with another evaluator.
"""
from fractions import Fraction
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import time

from flint import nmod_mat
import su3_optimized as fast
import su3_solve


def read(path):
    path=Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_text())


def row(entries):
    assert len({int(j) for j,n,d in entries})==len(entries)
    return {int(j):Fraction(n,d) for j,n,d in entries}


def rows(values):
    return list(map(row,values))


def verify_minor_certificate(values,certificate):
    if 'components' not in certificate:
        from relation_test import rank_receipt
        assert rank_receipt(values,prime=certificate['prime'])==certificate
        return certificate['rank']
    prime=certificate['prime'];covered_rows=[];covered_columns=[];rank=0
    for part in certificate['components']:
        source_rows=part['source_rows'];source_columns=part['source_columns']
        assert sorted({j for i in source_rows for j in values[i]})==source_columns
        assert set(part['rows'])<=set(source_rows) and set(part['columns'])<=set(source_columns)
        assert len(part['rows'])==len(set(part['rows']))==len(part['columns'])==len(set(part['columns']))
        entries=[]
        for i in part['rows']:
            entries.append([Fraction(values[i].get(j,0)).numerator*
                            pow(Fraction(values[i].get(j,0)).denominator,-1,prime)%prime for j in part['columns']])
        assert int(nmod_mat(entries,prime).det())==part['determinant']!=0
        rank+=len(part['rows']);covered_rows.extend(source_rows);covered_columns.extend(source_columns)
    assert len(set(covered_rows))==len(covered_rows)
    assert sorted(covered_rows)==[i for i,value in enumerate(values) if value]
    assert len(set(covered_columns))==len(covered_columns)
    assert rank==certificate['rank']
    return rank


def verify(directory):
    directory=Path(directory);started=time.monotonic()
    basis=read(directory/'basis.json.gz');frames=read(directory/'frames.json.gz')
    maps=read(directory/'maps.json.gz');g=read(directory/'generator.json.gz')
    summary=read(directory/'summary.json');ranks=read(directory/'rank_certificates.json')
    coordinates={};native_dimensions={};frame_count=0;relation_count=0
    for length in (6,7,8):
        formal=fast.characters.singlets(length,length)['dotted_singlets']
        dimension=fast.characters.singlets(length,3)['dotted_singlets']
        assert len(basis['cochains'][str(length)])==formal
        expected=fast.block_dimensions(length)
        chosen=[];coordinate=[None]*formal;offset=0;covered=[]
        for block in frames[str(length)]:
            key=tuple((tuple(tag),count) for tag,count in block['skeleton'])
            size=len(block['basis_rows'])
            assert size==len(block['columns'])==block['character_dimension']==expected[key]
            assert len(block['coordinates'])==len(block['indices'])
            matrix=nmod_mat(block['minor'],block['prime'])
            assert matrix.nrows()==matrix.ncols()==size
            assert int(matrix.det())==block['determinant_mod_prime']!=0
            assert len(set(block['columns']))==size
            chosen.extend(block['indices'][i] for i in block['basis_rows'])
            for i,entry in zip(block['indices'],block['coordinates']):
                coordinate[i]={offset+j:c for j,c in row(entry).items()}
            covered.extend(block['indices']);offset+=size;frame_count+=1
        assert sorted(covered)==list(range(formal))
        assert offset==dimension
        assert all(coordinate[j]=={i:Fraction(1)} for i,j in enumerate(chosen))
        if length<8:assert chosen==maps[str(length)]['source_basis']
        if length>6:assert chosen==maps[str(length-1)]['target_basis']
        coordinates[length]=coordinate;native_dimensions[length]=dimension
        relation_count+=formal-dimension
    stable={length:rows(maps[str(length)]['stable']) for length in (6,7)}
    finite={length:rows(maps[str(length)]['finite']) for length in (6,7)}
    for length in (6,7):
        left=su3_solve.native_products(stable[length],coordinates[length+1])
        right=su3_solve.native_products(coordinates[length],finite[length])
        assert left==right
    fast.zero_compositions(stable[6],stable[7])
    fast.zero_compositions(rows(g['stable_products']),stable[7])
    candidate=row(g['representative']);dual=row(g['dual'])
    products=rows(g['finite_products']);proper=rows(g['finite_proper'])
    assert proper==products
    assert su3_solve.native_products(rows(g['stable_products']),coordinates[7])==products
    pair=lambda value:sum(c*dual.get(j,0) for j,c in value.items())
    assert all(pair(value)==0 for value in finite[6]+products)
    assert pair(candidate)==1
    assert not fast.maps.sparse_combine(candidate,finite[7])
    incoming_lower=verify_minor_certificate(finite[6],ranks['incoming'])
    # Modular minors are lower bounds only. Every independent free-row
    # relation is verified against the ENTIRE rational differential.
    upper_certificate=read(directory/'incoming_rank_relations.json.gz')
    nullrows=rows(upper_certificate['relations'])
    free=upper_certificate['free_rows']
    assert len(nullrows)==len(free)==len(set(free))
    assert all(nullrows[i].get(j,0)==int(i==k) for i in range(len(nullrows)) for k,j in enumerate(free))
    fast.zero_compositions(nullrows,finite[6])
    incoming_exact=len(finite[6])-len(nullrows)
    assert incoming_exact==incoming_lower==summary['incoming_rank']
    outgoing_lower=int(su3_solve.extract.modular(finite[7],native_dimensions[8]).rank())
    closed_lower=int(su3_solve.extract.modular(finite[6]+products+[candidate],native_dimensions[7]).rank())
    assert outgoing_lower+closed_lower==native_dimensions[7]
    assert outgoing_lower==summary['outgoing_rank']
    complete_product_rank=verify_minor_certificate(finite[6]+products,ranks['stable_closed_finite_image'])
    # The exact dual vanishes on that span and is nonzero on a cycle, giving
    # an upper bound closed_lower-1, which equals the certified lower bound.
    assert complete_product_rank+1==closed_lower
    stable_out=verify_minor_certificate(stable[7],ranks['stable_outgoing'])
    stable_closed=verify_minor_certificate(stable[6]+rows(g['stable_products']),ranks['stable_closed_span'])
    assert stable_out+stable_closed==len(coordinates[7])
    closure=read(directory/'closure_relation.json')
    lifted={maps['7']['source_basis'][i]:c for i,c in candidate.items()}
    residual=fast.maps.sparse_combine(lifted,stable[7])
    assert residual==row(closure['stable_image']) and residual
    assert not fast.maps.sparse_combine(residual,coordinates[8])
    coefficients=row(closure['target_relation_coefficients'])
    reconstructed=dict(coefficients);chosen=maps['7']['target_basis']
    for j,c in coefficients.items():
        assert j not in chosen
        for k,value in coordinates[8][j].items():
            reconstructed[chosen[k]]=reconstructed.get(chosen[k],0)-c*value
    assert {j:c for j,c in reconstructed.items() if c}==residual
    factors=read(directory/'factors.json.gz')
    assert factors['archived_results_read'] is False
    assert all(lower==upper for key,(lower,upper) in factors['bounds'])
    recipe=read(directory/'proper_product_recipes.json')
    assert recipe['generated'] and recipe['all_recipes_proper']
    assert len(recipe['highest_weight_recipes'])==len(proper)
    assert all(len(factors)>=2 for value in recipe['highest_weight_recipes'] for factors,coefficient in value)
    cartan=read(directory/'cartan_injectivity.json')
    cartan_check=read(directory/'cartan_independent_verification.json')
    assert cartan['passed'] and cartan_check['passed'] and cartan['no_archived_Cartan_inputs']
    assert cartan['complete_middle_cohomology']==cartan['Cartan_image_rank']==summary['cohomology']
    assert cartan_check['entries_verified']==summary['cohomology']**2
    assert cartan_check['input_sha256']['cartan_injectivity.json']==hashlib.sha256((directory/'cartan_injectivity.json').read_bytes()).hexdigest()
    actual=dict(cohomology=native_dimensions[7]-incoming_exact-outgoing_lower,
                proper_products=complete_product_rank-incoming_exact,primitive_quotient=1,
                stable_kernel=stable_closed,stable_cycles_finite_image=complete_product_rank)
    assert all(summary[key]==value for key,value in actual.items())
    source_relations=len(coordinates[7])-native_dimensions[7]
    source_relations_closed=stable_closed-complete_product_rank
    image_source_relations=source_relations-source_relations_closed
    hit_target_relations=source_relations+closed_lower-stable_closed
    assert hit_target_relations-image_source_relations==summary['fortuitous_quotient']==1
    result=dict(passed=True,complete_native_dimensions=native_dimensions,complete_frames=frame_count,
                complete_finite_relations=relation_count,all_map_coordinate_identities=True,
                all_classical_and_product_homogeneous_directions=True,exact_rational_incoming_rank=incoming_exact,
                outgoing_rank=outgoing_lower,full_kernel_dimension=closed_lower,**actual,
                full_relation_quotient=[hit_target_relations,image_source_relations,1],
                proper_factor_coverage=factors['summary'],seconds=time.monotonic()-started)
    result['opposite_colour_parity_products_eliminated_by_full_Cartan_injectivity']=True
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('directory',type=Path)
    parser.add_argument('--receipt',type=Path,required=True);args=parser.parse_args()
    result=verify(args.directory)
    su3_solve.save(args.receipt,result)
    print(json.dumps(result,indent=2))
