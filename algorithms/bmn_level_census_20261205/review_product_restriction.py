"""Recover the Cartan rank and all integral relations by multiplying the individual restricted factors."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat, nmod_mat

from cartan_kernel import coefficient_rows
from compressed_images import setup
from product_quotient import recipes_at


def review(repository, record):
    setup(repository)
    group, weight, spin = record["group"], tuple(record["weight"]), record["spin"]
    family, admissible = recipes_at(group, weight, spin)
    allowed = set(map(tuple, admissible))
    recipes = sorted({tuple(r) for row in record["witnesses"] for _, r in row})
    if not set(recipes) <= allowed or any(len(r) < 2 for r in recipes):
        raise ValueError("A named factor product is outside the native charge")
    pieces = dict(zip(recipes, coefficient_rows(group, family, recipes), strict=True))
    rows = []
    for terms in record["witnesses"]:
        polynomial = Counter()
        for c, recipe in terms:
            for m, v in pieces[tuple(recipe)].items():
                polynomial[m] += c*v
        rows.append({m:v for m,v in polynomial.items() if v})
    columns = sorted(set().union(*rows))
    values = fmpz_mat([[row.get(m, 0) for m in columns] for row in rows])
    cartan = record["cartan"]
    count, rank = len(rows), values.rank()
    if (cartan["integral_coefficient_columns"] != len(columns) or cartan["cartan_rank"] != rank
            or count != record["product_rank"] or count != cartan["recipes"]):
        raise ArithmeticError("The full rational rank from the factor polynomials differs")
    minor = cartan["coefficient_minor"]
    cols = list(map(tuple, minor["monomials"]))
    if (len(minor["rows"]) != rank or len(set(minor["rows"])) != rank or len(set(cols)) != rank
            or not set(cols) <= set(columns) or any(i < 0 or i >= count for i in minor["rows"])):
        raise ValueError("Invalid Cartan coordinate minor")
    p = minor["prime"]
    det = int(nmod_mat([[rows[i].get(m,0) % p for m in cols] for i in minor["rows"]], p).det())
    if not det or det != minor["determinant"]:
        raise ArithmeticError("The named Cartan coefficient determinant differs")
    coefficients = []
    for relation in cartan["relations"]:
        coeff = [0]*count
        for i,c in relation["terms"]:
            if not 0 <= i < count or not c or coeff[i]:
                raise ValueError("Invalid integral relation")
            coeff[i] = c
        replaced = relation["replaced_product_row"]
        if not 0 <= replaced < count:
            raise ValueError("Invalid native replacement row")
        native_det = coeff[replaced]*record["determinant"] % record["prime"]
        if not native_det or native_det != relation["noncommuting_determinant"]:
            raise ArithmeticError("The named integral combination fails the native minor")
        coefficients.append(coeff)
    relations = fmpz_mat(len(coefficients), count, [c for row in coefficients for c in row])
    if (not (relations*values).is_zero() or relations.rank() != len(coefficients)
            or rank + len(coefficients) != count):
        raise ArithmeticError("The proposed integral relations do not span the full rational kernel")
    return dict(weight=list(weight), products=count, columns=len(columns), rank=rank,
                kernel=count-rank, determinant=det)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("records", nargs="+", type=Path)
    a = p.parse_args()
    for path in a.records:
        if path.suffix == ".zip":
            from middle_spins import read
            with ZipFile(path) as archive:
                scope, _, record = read(archive)
            if (record is None or "incoming_rank" not in record or record["spin"] != 3
                    or scope["group"] != record["group"] or scope["weight"] != record["weight"]):
                raise ValueError("The middle-spin archive must contain a matching native product record")
        else:
            record = json.loads(path.read_bytes())
        print(json.dumps(review(a.repository.resolve(), record)), flush=True)
