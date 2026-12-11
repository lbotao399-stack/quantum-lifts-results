"""Exact complete56-row coefficient chart on all eligible bilinear monomials.

A nonzero minor certifies only a lower bound on the full ordered relation
rank. Every row is an actual finite-colour identity and every coefficient
is computed in the native rational normalization. This program does not
infer a full relation rank from a sampled or selected coordinate chart.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import resource
import time

from relations import HigherScalarRelation, specifications
from flint import fmpq_mat

HERE = Path(__file__).resolve().parent


def bilinear_words(weight):
    # One plus/minus of each species per trace, and every degree-two
    # first-jet generator. Odd trace factors may occur only once.
    generators = sorted(g for g in product(range(2), range(2), range(3), range(3), range(3))
                        if sum(g) == 2)
    answers = []

    def visit(index, remaining, selected):
        if index == len(generators):
            if not any(remaining):
                answers.append(tuple(selected))
            return
        generator = generators[index]
        maximum = min(value // count for value, count in zip(remaining, generator) if count)
        if (generator[0] + generator[1]) % 2:
            maximum = min(maximum, 1)
        for number in range(maximum + 1):
            left = tuple(value-number*count for value,count in zip(remaining,generator))
            visit(index + 1, left, selected + [generator] * number)

    visit(0, tuple(weight), [])
    return sorted(answers)


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(reduced.ncols()) if reduced[i,j]) for i in range(rank)]


def run(power, grade, out, maximum_columns):
    started_wall, started_cpu = time.monotonic(), time.process_time()
    weight = (power-grade, power-grade, grade, grade, grade)
    all_words = bilinear_words(weight)
    words = all_words if maximum_columns is None else all_words[:maximum_columns]
    record = {'status':'running','power':power,'scalar_grade':grade,'colours':power+2*grade+1,
              'native_weight_dotted_first':weight,'full_bilinear_chart_size':len(all_words),
              'complete_bilinear_chart':len(words)==len(all_words),
              'words':words,'rows':[],
              'scope':'Exact56 native finite relations. The displayed minor is a lower bound until full-coordinate span identities or an independent upper bound are supplied.',
              'full_first_image_decision':False,'higher_differential_decision':False}

    def save():
        record.update(wall_seconds=time.monotonic()-started_wall,cpu_seconds=time.process_time()-started_cpu,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        out.write_text(json.dumps(record,separators=(',',':'))+'\n')

    save()
    for index, spec in enumerate(specifications()):
        relation = HigherScalarRelation(power,grade,spec)
        values = [str(relation.commuting_coefficient(word)) for word in words]
        record['rows'].append({'index':index,'specification':spec,'Pfaffian_degree':relation.pf_degree,
                               'ordered_coefficients':values})
        relation.clear()
        save()
        print(json.dumps({'row':index,'nonzero':sum(Fraction(value)!=0 for value in values),
                          'cpu_seconds':record['cpu_seconds']}),flush=True)
    matrix = fmpq_mat([row['ordered_coefficients'] for row in record['rows']])
    selected_rows = pivot_columns(matrix.transpose())
    selected_columns = pivot_columns(matrix)
    determinant = fmpq_mat([[matrix[i,j] for j in selected_columns] for i in selected_rows]).det()
    record.update(status='complete_exact_bilinear_chart',chart_rank=len(selected_rows),
                  selected_rows=selected_rows,selected_columns=selected_columns,
                  minor_determinant=str(determinant),
                  code_sha256={name:sha256((HERE/name).read_bytes()).hexdigest()
                               for name in ('relations.py','probe_relations.py')})
    save()
    print(json.dumps({key:record[key] for key in ('status','chart_rank','minor_determinant','cpu_seconds','wall_seconds')}),flush=True)
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power',type=int,default=10)
    parser.add_argument('--scalar-grade',type=int,default=4)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--maximum-columns',type=int)
    args = parser.parse_args()
    run(args.power,args.scalar_grade,args.out,args.maximum_columns)
