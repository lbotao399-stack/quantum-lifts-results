"""Degree-certified exact native identities on the prospectively fixed grid.

The degree bounds are proved in DUAL_PROOF.md; they are not inferred from
the numerical values. Every coordinate, relation and homogeneous freedom
belongs to the complete frozen native construction at each grid point.
"""
from fractions import Fraction
from hashlib import sha256
from math import factorial
from pathlib import Path
import argparse
import json
import time

from flint import fmpq, fmpq_mat, fmpq_poly
from normalized_coefficients import P, encoded

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parent/'structural_reduction_20261204'
PURE = (1,1,0,0,0)


def poly(values):
    return fmpq_poly([fmpq(value) for value in values])


def interpolate(points):
    answer = fmpq_poly([])
    for x,y in points:
        term = fmpq_poly([fmpq(str(y))])
        for other,_ in points:
            if other != x:
                term = term*(P-other)/(x-other)
        answer += term
    return answer


def core(word):
    return tuple(tuple(trace) for trace in word if tuple(trace)!=PURE)


def locate(power):
    suffix = 'final' if power in (6,9,10) else 'uniform'
    return FROZEN/'work'/f'p{power}-{suffix}-20261204'


def check(output):
    started=time.monotonic()
    declaration=json.loads((HERE/'REGISTER.json').read_text())
    grid=declaration['prospective_exact_identity_grid']
    assert grid==list(range(6,14))
    source_manifest=json.loads((FROZEN/'IMPLEMENTATION.json').read_text())['source_sha256']
    symbolic_path=HERE/'symbolic-relations.json'
    symbolic=json.loads(symbolic_path.read_text())
    assert symbolic['status']=='passed' and symbolic['rank']==3
    base=[core(word) for word in symbolic['complete_ordered_basis_at_p6']]
    assert len(base)==len(set(base))==257
    rows=[[poly(v) for v in row] for row in symbolic['all_56_ordered_rows']]
    scores=[poly(v) for v in symbolic['all_56_second_scores']]
    selected=symbolic['selected_rows']
    assert selected==[1,9,18]
    first_values=[[] for _ in base]
    raw_values=[]; third_values=[]; records=[]
    checked_coordinates=0
    for power in grid:
        work=locate(power)
        certificate_path=work/'certificate.json'
        certificate=json.loads(certificate_path.read_text())
        relations_path=work/'relations.json'
        relations=json.loads(relations_path.read_text())
        receipt=json.loads((work/'execution.json').read_text())
        assert receipt['source_sha256']==source_manifest
        assert receipt['status'] in ('passed','construction_only_pending_verification')
        assert receipt['certificate_sha256']==sha256(certificate_path.read_bytes()).hexdigest()
        assert certificate['relations_sha256']==sha256(relations_path.read_bytes()).hexdigest()
        assert certificate['source_sha256']==sha256((work/'source.json').read_bytes()).hexdigest()
        assert certificate['power']==power and certificate['colours']==power+5
        assert certificate['first_correction']['full_coordinate_equality']
        assert certificate['first_correction']['all_homogeneous_freedom_retained']
        actual_cores=[core(word) for word in relations['complete_stable_quotient_basis']]
        assert len(actual_cores)==len(set(actual_cores))==257 and set(actual_cores)==set(base)
        positions={word:i for i,word in enumerate(actual_cores)}
        ordered_factor=fmpq(factorial(power-6),2**(power-6))
        raw_factor=fmpq(factorial(power-6),(-2)**(power-6))
        change=fmpq_mat(relations['cartan_change'])
        assert change.rank()==257
        coordinates=fmpq_mat([row['cartan'] for row in relations['rows']])
        ordered=coordinates*change.inv()
        for i in range(56):
            for j,word in enumerate(base):
                assert rows[i][j](power)==ordered_factor*ordered[i,positions[word]], ('finite_row',power,i,j)
                checked_coordinates+=1
            assert scores[i](power)==raw_factor*fmpq(relations['rows'][i]['second_score'])
        for j,word in enumerate(base):
            first=ordered_factor*fmpq(certificate['source_action']['complete_first_trace'][positions[word]])
            first_values[j].append((power,first))
        raw_values.append((power,raw_factor*fmpq(certificate['canonical_raw_third_pairing'])))
        third_values.append((power,ordered_factor*fmpq(certificate['third_differential_in_original_S_convention'])))
        prescribed=[fmpq(15*power*(power-3),2*(power-5)),fmpq(-15*power,power-5),fmpq(-15*power)]
        found={i:fmpq(v) for i,v in zip(certificate['first_correction']['selected_rows'],
                                      certificate['first_correction']['coefficients']) if fmpq(v)}
        assert found==dict(zip(selected,prescribed)),('correction_coefficients',power,found)
        records.append({'power':power,'colours':power+5,'level':6*power,
                        'third_differential_original_S':certificate['third_differential_in_original_S_convention'],
                        'normalized_raw_third':str(raw_values[-1][1]),
                        'normalized_original_third':str(third_values[-1][1]),
                        'frozen_run_status':receipt['status'],
                        'complete_columns':certificate['complete_adjoint_column_counts'],
                        'certificate_sha256':sha256(certificate_path.read_bytes()).hexdigest(),
                        'relations_sha256':sha256(relations_path.read_bytes()).hexdigest(),
                        'source_sha256':certificate['source_sha256'],
                        'execution_sha256':sha256((work/'execution.json').read_bytes()).hexdigest()})
        print(json.dumps({'power':power,'all_native_coordinates_match':True}),flush=True)
    first_polynomials=[interpolate(v) for v in first_values]
    assert max(v.degree() for v in first_polynomials)<=5
    cleared_weights=[15*P*(P-3)/2,-15*P,-15*P*(P-5)]
    for j,value in enumerate(first_polynomials):
        assert (P-5)*value==sum((weight*rows[index][j] for index,weight in zip(selected,cleared_weights)),fmpq_poly([]))
    raw=interpolate(raw_values)
    assert raw.degree()<=6
    assert raw==-360*(P-2)*(P**2-P-18)
    finite_numerator=sum((weight*scores[index] for index,weight in zip(selected,cleared_weights)),fmpq_poly([]))
    finite=finite_numerator//(P-5)
    assert finite*(P-5)==finite_numerator
    assert finite==1080*P*(P-5)*(P-2)
    third=raw+finite
    assert third==720*(P-2)*(P**2-7*P+9)
    assert all(third(p)==v for p,v in third_values)
    assert interpolate([(p,(p-5)*v) for p,v in third_values])==(P-5)*third
    record={'status':'passed','family':'Every integer p>=6, SO(p+5)',
            'method':'Exact polynomial identities with proved degree bounds; no empirical extrapolation.',
            'identity_grid':grid,'grid_records':records,
            'complete_ordered_first_image_polynomials':[encoded(v) for v in first_polynomials],
            'first_image_normalization':'(p-6)!/2^(p-6)',
            'complete_first_image_coordinates':257,
            'finite_relation_coordinate_checks_on_grid':checked_coordinates,
            'all_257_cleared_first_continuation_identities_zero':True,
            'complete_finite_descent_certificate_sha256':sha256(symbolic_path.read_bytes()).hexdigest(),
            'normalized_raw_third_polynomial':encoded(raw),
            'normalized_finite_correction_polynomial':encoded(finite),
            'normalized_third_polynomial':encoded(third),
            'raw_formula':'-360*(p-2)*(p*p-p-18)',
            'finite_formula':'1080*p*(p-5)*(p-2)',
            'original_source_formula':'2^(p-6)/(p-6)! * 720*(p-2)*(p*p-7*p+9)',
            'positivity':'Write p=6+q with integer q>=0:720*(q+4)*(q*q+5*q+3)>0;2^q/q!>0.',
            'source_normalization_changed':False,'target_normalization_changed':False,
            'formal_scope':'Complete third-differential incoming certificate, full earlier target-image annihilation and all homogeneous correction freedom.',
            'scope_limit':'No complete primitive-family classification or untwisted energy claim.',
            'source_hashes':{name:sha256((HERE/name).read_bytes()).hexdigest() for name in
                             ['check_uniform.py','normalized_coefficients.py','build_relations.py','symbolic_dual.py','DUAL_PROOF.md','REGISTER.json']},
            'wall_seconds':time.monotonic()-started}
    output.write_text(json.dumps(record,separators=(',',':'))+'\n')
    print(json.dumps({'status':'passed','formula':record['original_source_formula']}),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=HERE/'uniform-certificate.json')
    check(parser.parse_args().out)
