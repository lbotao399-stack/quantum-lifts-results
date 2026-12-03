"""Generate the complete proper-product representatives without saved recipes."""
from collections import Counter,defaultdict
from fractions import Fraction
from math import gcd
from pathlib import Path
import argparse
import hashlib
import json
import time

from flint import fmpz_mat,fmpq_mat
from proper_factors import recipes,cartan_product,graviton_weight
from products import family,raised_recipe,combination


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();started=time.monotonic()
    grouped=defaultdict(list)
    for recipe in recipes(7,3,4,4):
        grouped[tuple(sorted(map(family,recipe)))].append(recipe)
    terms_out=[];cartan_rows=[]
    for _,group in sorted(grouped.items()):
        images=[raised_recipe(recipe) for recipe in group]
        keys=sorted({key for row in images for key in row});index={key:i for i,key in enumerate(keys)}
        matrix=fmpz_mat(len(keys),len(group))
        for j,row in enumerate(images):
            for key,value in row.items():matrix[index[key],j]=value
        kernel,dimension=matrix.nullspace()
        for k in range(dimension):
            coefficients={i:int(kernel[i,k]) for i in range(len(group)) if kernel[i,k]}
            divisor=gcd(*coefficients.values())
            terms=[(group[i],value//divisor) for i,value in coefficients.items()]
            # Check literal native closure and dotted raising before any Cartan
            # evaluation. Cartan polynomials only supply independence witnesses.
            combination(terms)
            row=Counter()
            for recipe,c in terms:
                for monomial,v in cartan_product(recipe).items():row[monomial]+=c*v
            row={key:value for key,value in row.items() if value}
            if row:
                terms_out.append(terms);cartan_rows.append(row)
    columns=sorted({key for row in cartan_rows for key in row});lookup={key:i for i,key in enumerate(columns)}
    matrix=fmpq_mat(len(columns),len(cartan_rows))
    for j,row in enumerate(cartan_rows):
        for key,value in row.items():matrix[lookup[key],j]=str(value)
    reduced,rank=matrix.rref()
    chosen=[next(j for j in range(len(cartan_rows)) if reduced[i,j]) for i in range(rank)]
    full_weight=graviton_weight(7,3,4,4)
    raised_weight=graviton_weight(7,3,5,3)
    assert rank==full_weight-raised_weight
    result=dict(constructed_from_charges=True,input_answer_artifacts=False,
                theta=[3,0,0],dotted=[4,4],length=7,
                full_weight_rank=full_weight,raised_weight_rank=raised_weight,
                proper_product_dimension=rank,
                highest_weight_recipes=[terms_out[i] for i in chosen],
                exact_native_closure_checked=len(terms_out),
                construction_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                seconds=time.monotonic()-started)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='highest_weight_recipes'}),flush=True)


if __name__=='__main__':main()
