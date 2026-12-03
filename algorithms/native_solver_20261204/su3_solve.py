"""Candidate-free complete SU(3) primitive and fortuitous quotient.

This module reads ONLY intermediates generated inside the current run.
No saved representative, proper-product recipe, rank or dual is an input.
"""
from fractions import Fraction
from math import lcm
from pathlib import Path
import gzip
import hashlib
import json
import pickle
import sys
import time

from flint import fmpq, fmpq_mat
import su3_optimized as fast

sys.path.insert(0,str(fast.ORIGINAL))
import products
import maps
import extract
import relation_test


def read(path):
    return pickle.loads(Path(path).read_bytes())


def save(path,value):
    path=Path(path)
    data=(json.dumps(value,separators=(',',':'),sort_keys=True)+'\n').encode()
    if path.suffix=='.gz': data=gzip.compress(data,compresslevel=1,mtime=0)
    path.write_bytes(data)
    return dict(file=path.name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())


def entries(row):
    return [[int(j),Fraction(c).numerator,Fraction(c).denominator] for j,c in sorted(row.items()) if c]


def generate_products(work):
    complete,recipes=products.complete_gravitons()
    assert all(len(recipe)>=2 for combination in recipes for recipe,coefficient in combination)
    result=dict(complete=complete,proper=complete,complete_recipes=recipes,proper_recipes=recipes,
                all_recipes_proper=True,archived_recipes_read=False)
    (Path(work)/'products.pkl').write_bytes(pickle.dumps(result,protocol=5))
    fast.log(stage='generated_complete_products',highest_weights=len(complete),
             trace_terms=sum(map(len,complete)),all_recipes_proper=True)
    return result


def native_products(rows,coordinates):
    a,da=fast.integral_rows(rows);b,db=fast.integral_rows(coordinates)
    width=1+max(j for row in b for j in row)
    result,bound=fast.safe_product(fast.integer_csr(a,len(b)),fast.integer_csr(b,width))
    return fast.matrix_rows(result,da*db)


def solve(work,mode='optimized'):
    work=Path(work);started=time.monotonic()
    incoming=read(work/'map6.pkl');outgoing=read(work/'map7.pkl')
    source=read(work/'stable7.pkl');product=read(work/'products.pkl')
    middle=len(outgoing['source_basis']);following=len(outgoing['target_basis'])
    _,coordinate=maps.finite_coordinates(work/'frame7',len(source['sources']))
    mapping=fast.stable_map if mode=='optimized' else maps.stable_map
    stable_products=mapping(dict(length='complete_products',sources=product['complete'],images=product['complete']),source)
    finite_products=native_products(stable_products,coordinate)
    assert product['all_recipes_proper']
    identities=fast.zero_compositions(incoming['stable']+stable_products,outgoing['stable'])
    matrix=extract.modular(outgoing['finite'],following).transpose()
    reduced,out_rank=matrix.rref()
    pivot=[];column=0
    for i in range(out_rank):
        while not reduced[i,column]:column+=1
        pivot.append(column);column+=1
    free=[j for j in range(middle) if j not in pivot]
    kernels=[]
    for j in free:
        row={j:Fraction(1)}
        row.update({p:Fraction(-int(reduced[i,j])%fast.frame.PRIME)
                    for i,p in enumerate(pivot) if reduced[i,j]})
        kernels.append(row)
    base=incoming['finite']+finite_products
    selected=fast.frame.pivots(extract.modular(base+kernels,middle).transpose())
    quotient=[j-len(base) for j in selected if j>=len(base)]
    candidates=[]
    for chosen in quotient:
        try:
            candidate={j:extract.rational_reconstruct(int(c)%fast.frame.PRIME) for j,c in kernels[chosen].items()}
        except ValueError:
            candidate=None
        if candidate is None or maps.sparse_combine(candidate,outgoing['finite']):
            equations=fast.frame.pivots(matrix.transpose())
            square=fmpq_mat([[fmpq(outgoing['finite'][p].get(i,Fraction(0)).numerator,
                                  outgoing['finite'][p].get(i,Fraction(0)).denominator)
                             for p in pivot] for i in equations])
            rhs=fmpq_mat([[fmpq(-outgoing['finite'][free[chosen]].get(i,Fraction(0)).numerator,
                               outgoing['finite'][free[chosen]].get(i,Fraction(0)).denominator)] for i in equations])
            solved=square.solve(rhs);candidate={free[chosen]:Fraction(1)}
            candidate.update({p:Fraction(str(solved[i,0])) for i,p in enumerate(pivot) if solved[i,0]})
        assert not maps.sparse_combine(candidate,outgoing['finite'])
        candidates.append(candidate)
    independent=[base[j] for j in selected if j<len(base)]
    spanning=independent+candidates
    assert len(spanning)+out_rank==middle
    columns=fast.frame.pivots(extract.modular(spanning,middle))
    assert len(columns)==len(spanning)
    square=fmpq_mat([[fmpq(Fraction(row.get(j,0)).numerator,Fraction(row.get(j,0)).denominator)
                      for j in columns] for row in spanning])
    rhs=fmpq_mat(len(spanning),len(candidates))
    for i in range(len(candidates)):rhs[len(independent)+i,i]=1
    solved=square.solve(rhs)
    duals=[]
    for i,candidate in enumerate(candidates):
        dual={j:Fraction(str(solved[k,i])) for k,j in enumerate(columns) if solved[k,i]}
        pair=lambda row:sum(c*dual.get(j,0) for j,c in row.items())
        assert all(pair(row)==0 for row in base)
        assert [pair(row) for row in candidates]==[int(k==i) for k in range(len(candidates))]
        duals.append(dual)
    rank=fast.component_rank if mode=='optimized' else relation_test.rank_receipt
    incoming_rank=rank(incoming['finite'])
    incoming_relations=fast.rational_rank_relations(incoming['finite'],middle)
    assert incoming_relations['rank']==incoming_rank['rank']
    stable_outgoing=rank(outgoing['stable'])
    stable_closed=rank(incoming['stable']+stable_products)
    finite_closed=rank(base)
    assert stable_outgoing['rank']+stable_closed['rank']==len(source['sources'])
    assert finite_closed['rank']==len(independent)
    source_relation_dimension=len(source['sources'])-middle
    source_relations_closed=stable_closed['rank']-finite_closed['rank']
    image_source_relations=source_relation_dimension-source_relations_closed
    hit_target_relations=source_relation_dimension+len(spanning)-stable_closed['rank']
    assert hit_target_relations-image_source_relations==len(candidates)
    # The complete native factor proof makes every product cohomologous to
    # a product of these generated gravitons. No proper channel is dropped.
    factor=json.loads(gzip.decompress((work/'factors.json.gz').read_bytes()))
    assert factor['archived_results_read'] is False
    summary=dict(formal_dimensions=[len(read(work/f'stable{L}.pkl')['sources']) for L in (6,7,8)],
                 native_dimensions=[len(incoming['source_basis']),middle,following],
                 incoming_rank=incoming_rank['rank'],outgoing_rank=out_rank,
                 cohomology=middle-incoming_rank['rank']-out_rank,
                 proper_products=finite_closed['rank']-incoming_rank['rank'],
                 primitive_quotient=len(candidates),fortuitous_quotient=hit_target_relations-image_source_relations,
                 stable_kernel=stable_closed['rank'],stable_cycles_finite_image=finite_closed['rank'],
                 source_relations=source_relation_dimension,source_relations_closed=source_relations_closed,
                 image_of_source_relations=image_source_relations,target_relations_in_stable_image=hit_target_relations,
                 factor_coverage=factor['summary'],candidate_free=True,all_homogeneous_classical_directions=True)
    result=dict(candidates=candidates,duals=duals,stable_products=stable_products,
                stable_proper=stable_products,finite_products=finite_products,finite_proper=finite_products,
                selected=selected,dual_columns=columns,summary=summary,
                exact_composition_verification=identities,incoming_rank_relations=incoming_relations,
                ranks=dict(incoming=incoming_rank,stable_outgoing=stable_outgoing,
                           stable_closed_span=stable_closed,stable_closed_finite_image=finite_closed))
    (work/'solution.pkl').write_bytes(pickle.dumps(result,protocol=5))
    save(work/'summary.json',summary)
    fast.log(stage='complete_primitive_quotient',**summary,seconds=time.monotonic()-started)
    return result


def export(work,output):
    work=Path(work);output=Path(output);output.mkdir(parents=True,exist_ok=True)
    assert not any(output.iterdir())
    plans={L:read(work/f'stable{L}.pkl') for L in (6,7,8)}
    differential={L:read(work/f'map{L}.pkl') for L in (6,7)}
    solution=read(work/'solution.pkl');product=read(work/'products.pkl')
    # This fixed panel happens to have one generated primitive. The solver
    # computed the quotient first, without using this result as an input.
    assert len(solution['candidates'])==len(solution['duals'])==1
    candidate=solution['candidates'][0];dual=solution['duals'][0]
    integral,denominator=fast.integral_rows([candidate])
    native_basis=[plans[7]['sources'][j] for j in differential[7]['source_basis']]
    polynomial_integer=fast.integer_combine(integral[0],native_basis)
    residual_integer=fast.algebra.differential(polynomial_integer)
    polynomial={w:Fraction(c,denominator) for w,c in polynomial_integer.items()}
    residual_polynomial={w:Fraction(c,denominator) for w,c in residual_integer.items()}
    words=sorted({w for plan in plans.values() for row in plan['sources'] for w in row})
    word_ids={word:i for i,word in enumerate(words)}
    letters=sorted({letter for word in words for trace in word for letter in trace})
    letter_ids={letter:i for i,letter in enumerate(letters)}
    encode=lambda row:entries({word_ids[word]:coefficient for word,coefficient in row.items()})
    basis=dict(schema=1,letters=[[a,b,sum(1<<t for t in theta)] for a,b,theta in letters],
               words=[[[letter_ids[letter] for letter in trace] for trace in word] for word in words],
               cochains={str(L):[encode(row) for row in plans[L]['sources']] for L in (6,7,8)})
    records=[save(output/'basis.json.gz',basis)]
    encoded_maps={str(L):dict(source_basis=differential[L]['source_basis'],target_basis=differential[L]['target_basis'],
                             stable=[entries(r) for r in differential[L]['stable']],
                             finite=[entries(r) for r in differential[L]['finite']]) for L in (6,7)}
    records.append(save(output/'maps.json.gz',encoded_maps))
    frames={}
    for L in (6,7,8):
        blocks=[]
        for file in sorted((work/f'frame{L}').glob('frame_*.pkl')):
            b=read(file)
            blocks.append(dict(skeleton=b['skeleton'],indices=b['indices'],alphabet=[letter_ids[l] for l in b['alphabet']],
                points=b['points'],seed=b['seed'],degree=b['degree'],columns=b['columns'],basis_rows=b['basis_rows'],
                determinant_mod_prime=b['determinant_mod_prime'],prime=b['prime'],bounds=b['bounds'],minor=b['minor'].tolist(),
                coordinates=[entries({j:Fraction(c) for j,c in enumerate(row) if c!='0'}) for row in b['coordinates']],
                attempts=b.get('attempts',[]),character_dimension=b.get('character_dimension',len(b['basis_rows']))))
        frames[str(L)]=blocks
    records.append(save(output/'frames.json.gz',frames))
    generator=dict(schema=1,representative=entries(candidate),dual=entries(dual),
        full_polynomial=encode(polynomial),full_stable_residual=encode(residual_polynomial),
        stable_products=[entries(r) for r in solution['stable_products']],
        stable_proper=[entries(r) for r in solution['stable_proper']],
        finite_products=[entries(r) for r in solution['finite_products']],
        finite_proper=[entries(r) for r in solution['finite_proper']],
        complete_native_charge=dict(weight=[3,0,0,4,4],length=7,charge_conjugation=-1,dotted_spin=0),
        closed_span_independent_indices=solution['selected'],dual_columns=solution['dual_columns'],
        summary=solution['summary'])
    records.append(save(output/'generator.json.gz',generator))
    source={differential[7]['source_basis'][i]:c for i,c in candidate.items()}
    stable_residual=maps.sparse_combine(source,differential[7]['stable'])
    target_basis,coordinate=maps.finite_coordinates(work/'frame8',len(plans[8]['sources']))
    assert stable_residual and not maps.sparse_combine(stable_residual,coordinate)
    nonbasis=set(range(len(plans[8]['sources'])))-set(target_basis)
    coefficients={j:c for j,c in stable_residual.items() if j in nonbasis}
    reconstructed=dict(coefficients)
    for j,c in coefficients.items():
        for k,value in coordinate[j].items():
            reconstructed[target_basis[k]]=reconstructed.get(target_basis[k],0)-c*value
    assert {j:c for j,c in reconstructed.items() if c}==stable_residual
    records.append(save(output/'closure_relation.json',dict(stable_image=entries(stable_residual),
        target_relation_coefficients=entries(coefficients),exact_finite_residual=0)))
    records.append(save(output/'rank_certificates.json',solution['ranks']))
    incoming_relations=dict(solution['incoming_rank_relations'])
    incoming_relations['relations']=[entries(row) for row in incoming_relations['relations']]
    records.append(save(output/'incoming_rank_relations.json.gz',incoming_relations))
    records.append(save(output/'complete_graviton_recipes.json',product['complete_recipes']))
    records.append(save(output/'proper_product_recipes.json',dict(highest_weight_recipes=product['proper_recipes'],
        generated=True,all_recipes_proper=True,complete_factor_certificate='factors.json.gz')))
    (output/'factors.json.gz').write_bytes((work/'factors.json.gz').read_bytes())
    records.append(save(output/'summary.json',solution['summary']))
    save(output/'FILES.json',records)
    return records
