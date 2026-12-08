"""Certify a Ward rank by an exact minor and full rational kernel substitutions."""
from math import gcd, lcm

from flint import fmpq, fmpz_mat, nmod_mat


def clear(model):
    model.upper_vector.cache_clear()
    model.lower_vector.cache_clear()


def selected_block(model, seeds, columns, colours):
    rows = {}
    for first in range(columns):
        model.vectors = {ij:{term:x for term,x in v.items() if term[0] == first}
                         for ij,v in seeds.items()}
        for r in colours:
            for (column, word),value in model.test(0,0,r).items():
                rows.setdefault((r,*word),{})[column] = value
            model.upper_vector.cache_clear()
        clear(model)
    matrix = []
    for key, entries in sorted(rows.items()):
        den = lcm(*(int(fmpq(x).denominator) for x in entries.values()))
        matrix.append([*key,den,[int(den*entries.get(k,0)) for k in range(columns)]])
    return matrix


def compact_rank(model, seed_vectors, item, power):
    columns = item["stop"]
    selected = [0,1]
    prime = 1009
    while True:
        table = selected_block(model,seed_vectors,columns,selected)
        transpose = nmod_mat([[x%prime for x in row[-1]] for row in table],prime).transpose()
        reduced,rank = transpose.rref()
        positions = [next(k for k in range(len(table)) if reduced[i,k]) for i in range(rank)]
        rows = [table[k] for k in positions]
        block = fmpz_mat([row[-1] for row in rows])
        kernel, dim = block.nullspace()
        if dim != columns-rank:
            raise ArithmeticError("The selected rows have different rational and modular ranks")
        generators = []
        failed = None
        for j in range(dim):
            vector = [int(kernel[k,j]) for k in range(columns)]
            scale = gcd(*vector) * (1 if next(x for x in vector if x)>0 else -1)
            vector = [x//scale for x in vector]
            model.vectors = {}
            for ij, values in seed_vectors.items():
                combined = {}
                for (k,word),value in values.items():
                    term = (0,word)
                    combined[term] = combined.get(term,0) + vector[k]*value
                model.vectors[ij] = {key:x for key,x in combined.items() if x}
            for r in range(52):
                if model.test(0,0,r):
                    failed = r
                    break
                model.upper_vector.cache_clear()
            clear(model)
            if failed is not None:
                break
            generators.append(vector)
        if failed is None:
            coordinates = sum(len(power.words(w)) for w in model.c.weights)
            item.update(rank=rank,free=dim,rational_kernel=generators)
            return rows, dict(external_colours=52,coordinates_per_vector=coordinates,
                              rational_residuals_checked=dim*coordinates,nonzero_residuals=0)
        if failed in selected:
            raise ArithmeticError("A nonzero rational constraint is invisible at the certificate prime")
        selected.append(failed)
