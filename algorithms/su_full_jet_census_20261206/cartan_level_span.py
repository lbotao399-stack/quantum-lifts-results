"""Construct products, translations and separating Cartan coefficients at a full physical level."""
import argparse
from collections import Counter
from array import array
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import random
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

from flint import fmpz_mat, nmod_mat

from cartan_dressings import (Diagonal, PRIME, archived_dressings, coefficient_rows, dressing_columns,
                              native_parents, pivot_indices, translation_upper)
from low_levels import native, save
from orbit_level import PERMUTATIONS, dimensions, dominant, rename_weight


def span(columns, labels, products, upper):
    if not columns:
        return None
    keys = coefficient_rows(columns, upper)
    if not keys:
        raise ArithmeticError("Nonzero diagonal polynomials lost every coefficient modulo the prime")
    entries = [[poly.get(key, 0) for poly in columns] for key in keys]
    return ranks_on_coefficients(entries, keys, labels, products)


def ranks_on_coefficients(entries, keys, labels, products):
    matrix = nmod_mat([[v % PRIME for v in row] for row in entries], PRIME)
    basis = pivot_indices(matrix)
    det = int(nmod_mat([[row[j] % PRIME for j in basis] for row in entries], PRIME).det())
    if len(basis) != len(keys) or not det:
        raise ArithmeticError("The chosen dual coefficients fail to separate the cycles")
    proper = fmpz_mat([row[:products] for row in entries]).rank() if products else 0
    translations = fmpz_mat([row[products:] for row in entries]).rank() if products<len(labels) else 0
    return dict(dimension=len(keys), products=proper, translations=translations,
                intersection=proper+translations-len(keys), monomials=keys,
                basis=[labels[j] for j in basis], determinant=det)


def exact_sparse_rank(matrix, exact):
    """Compute the rational rank on each connected component of the coefficient support."""
    import numpy as np
    from scipy.sparse import bmat
    from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching
    from sparse_minor import compressed_minor

    if not matrix.nnz:
        return 0
    support = matrix.copy()
    support.data = np.ones(support.nnz, dtype=np.int8)
    _, groups = connected_components(bmat([[None, support], [support.T, None]], format="csr"),
                                     directed=False)
    height = matrix.shape[0]
    by_row, by_column = {}, {}
    for i in np.flatnonzero(np.diff(matrix.indptr)):
        by_row.setdefault(groups[i], []).append(i)
    for j in np.unique(matrix.indices):
        by_column.setdefault(groups[height+j], []).append(j)
    residues = np.asarray([c % PRIME for c in exact], dtype=np.intc)
    rank = 0
    for group, rows in by_row.items():
        block = matrix[rows][:, by_column[group]]
        upper = int(np.count_nonzero(maximum_bipartite_matching(block, perm_type="column") >= 0))
        mod = block.copy()
        mod.data = residues[mod.data]
        mod.eliminate_zeros()
        witness = compressed_minor(mod.shape[1], mod.indptr, mod.indices, mod.data)
        lower = len(witness["columns"])
        if lower == upper:
            rank += lower
            continue
        integral = fmpz_mat(*block.shape)
        for i in range(block.shape[0]):
            for k in range(block.indptr[i], block.indptr[i+1]):
                integral[i, int(block.indices[k])] = exact[block.data[k]]
        native_rank = integral.rank()
        if not lower <= native_rank <= upper:
            raise ArithmeticError("Incompatible modular, rational and support ranks")
        rank += native_rank
    return rank


def batched_profile(matrix, residues, block_size=768):
    """Find the original lexicographic rank minor while discarding dependent columns."""
    import numpy as np
    from sparse_minor import compressed_minor

    if block_size < 1:
        raise ValueError("A column batch must be nonempty")

    def reduce(indices):
        block = matrix[:, indices].tocsr()
        for start in range(0, block.nnz, 262144):
            section = block.data[start:start+262144]
            section[:] = residues[section]
        block.eliminate_zeros()
        occupied = np.flatnonzero(np.diff(block.indptr))
        offsets = np.append(block.indptr[occupied], np.intc(block.nnz))
        minor = compressed_minor(len(indices), offsets, block.indices, block.data)
        return indices[minor["rows"]], occupied[minor["columns"]], minor["determinant"]

    columns = np.arange(matrix.shape[1], dtype=np.intc)
    if len(columns) > block_size:
        bases = [reduce(columns[i:i+block_size])[0] for i in range(0, len(columns), block_size)]
        while len(bases) > 2:
            joined = [reduce(np.concatenate((bases[i], bases[i+1])))[0]
                      for i in range(0, len(bases)-1, 2)]
            if len(bases) % 2:
                joined.append(bases[-1])
            bases = joined
        columns = np.concatenate(bases)
    basis, rows, determinant = reduce(columns)
    return basis.tolist(), rows.tolist(), determinant


def compact_span(dressings, diagonal, translation_limit=None):
    import numpy as np
    from scipy.sparse import csc_matrix

    # Permuting the first N-1 colours fixes the last traceless entry. Rows
    # in one monomial orbit differ only by the exterior reordering sign.
    colours = diagonal.n-1
    even_mask = sum(((1 << diagonal.width)-1) << (diagonal.width*colours*i)
                    for i in range(len(diagonal.basis)))
    odd_mask = sum(1 << (colours*i) for i in range(len(diagonal.basis)))

    @lru_cache(maxsize=8192)
    def representative(key):
        even, odd = key
        lanes = [((even >> (diagonal.width*j)) & even_mask, (odd >> j) & odd_mask)
                 for j in range(colours)]
        return all(a >= b for a,b in zip(lanes,lanes[1:]))

    monomials, coefficients = {}, {}
    offsets, row_ids, codes = array("i", [0]), array("i"), array("i")
    labels = []
    for label, polynomial in dressings:
        labels.append(label)
        for key, coefficient in polynomial.items():
            if not representative(key):
                continue
            row_ids.append(monomials.setdefault(key, len(monomials)))
            codes.append(coefficients.setdefault(coefficient, len(coefficients)))
        offsets.append(len(row_ids))
    if not labels:
        return None
    exact = list(coefficients)
    matrix = csc_matrix((np.frombuffer(codes, dtype=np.intc), np.frombuffer(row_ids, dtype=np.intc),
                         np.frombuffer(offsets, dtype=np.intc)), shape=(len(monomials), len(labels)))
    del row_ids, codes, offsets, coefficients
    representative.cache_clear()
    keys = list(monomials)
    random.Random(1795).shuffle(keys)
    permutation = np.empty(len(keys), dtype=np.intc)
    for i, key in enumerate(keys):
        permutation[monomials[key]] = i
    for start in range(0, matrix.nnz, 262144):
        section = matrix.indices[start:start+262144]
        section[:] = permutation[section]
    matrix.has_sorted_indices = False
    del permutation
    del monomials
    residues = np.asarray([c % PRIME for c in exact], dtype=np.intc)
    basis, pivots, determinant = batched_profile(matrix, residues)
    keys = [keys[i] for i in pivots]
    if not keys:
        raise ArithmeticError("Nonzero diagonal polynomials lost every coefficient modulo the prime")
    if all(len(label) == 8 for label in labels):
        return dict(dimension=len(keys), products=len(keys), translations=0, intersection=0,
                    monomials=keys, basis=[labels[j] for j in basis], determinant=determinant)
    selected = matrix[pivots].tocsr()
    del matrix
    products = sum(len(label) == 8 for label in labels)
    proper = (len(keys) if all(j < products for j in basis)
              else exact_sparse_rank(selected[:, :products], exact))
    translated = selected[:, products:]
    if translation_limit is None:
        translations = exact_sparse_rank(translated, exact)
    else:
        lower = len(batched_profile(translated.tocsc(), residues)[0])
        if lower > translation_limit:
            raise ArithmeticError("The translation minor violates the commuting-derivative bound")
        translations = lower if lower == translation_limit else exact_sparse_rank(translated, exact)
    return dict(dimension=len(keys), products=proper, translations=translations,
                intersection=proper+translations-len(keys), monomials=keys,
                basis=[labels[j] for j in basis], determinant=determinant)


def column(su, base, n, w, dy, compact=False, checkpoint=None, allow_partial=False):
    diagonal = Diagonal(n, w)
    parents = native_parents(base,n,w,counts_only=compact)
    limit = {p:sum(p*(-1)**y*finite for (y,par),(_,finite) in dy.items() if par==p) for p in (-1,1)}
    remaining = limit.copy()
    rows = []
    for y in range(sum(w)+1):
        p = (-1)**y
        if not dy[y,p][1]:
            continue
        path = checkpoint / f"{y}.json" if checkpoint else None
        if path and path.is_file():
            record = json.loads(path.read_bytes())
        else:
            if compact:
                bound = translation_upper(base, n, w, y, p, parents, diagonal)
                record = compact_span(archived_dressings(su, diagonal, base, n, parents, w, y, p),
                                      diagonal, bound)
            else:
                columns, labels, products = dressing_columns(su, diagonal, parents, w, y, p)
                record = span(columns, labels, products, remaining[p])
            if path:
                with NamedTemporaryFile(mode="w", dir=checkpoint, delete=False) as out:
                    json.dump(record, out, separators=(",", ":"))
                Path(out.name).replace(path)
                print("length", w, y, record["dimension"] if record else 0, flush=True)
        if record is not None:
            remaining[p] -= record["dimension"]
            if remaining[p] < 0:
                raise ArithmeticError(("More independent cycles than the signed character", n, w, y, p))
            rows.append(dict(length=y, parity=p, **record))
    if any(remaining.values()) and not allow_partial:
        raise ArithmeticError(("Products and translations have not exhausted the signed character", n,w,remaining))
    diagonal.word.cache_clear()
    diagonal.trace.cache_clear()
    record = dict(weight=w, colours=n, nonzero_sectors=rows)
    if any(remaining.values()):
        record["unreached_signed_index"] = [remaining[-1], remaining[1]]
    return record


def solve(repository, data, base, n, level, scratch, destination, compact=False, weight=None,
          allow_partial=False, dotted_only=False, dotted_degree=None):
    if dotted_degree is not None and (dotted_degree < 0 or dotted_only or weight is not None):
        raise ValueError("Select a single nonnegative dotted degree as the charge scope")
    if allow_partial and weight is None and not dotted_only and dotted_degree is None:
        raise ValueError("Select a charge or a dotted sector for partial rank bounds")
    su = native(repository)
    charges = dimensions(data,n,level)
    if dotted_only:
        charges = {w:rows for w,rows in charges.items() if any(w[:2])}
    if dotted_degree is not None:
        charges = {w:rows for w,rows in charges.items() if sum(w[:2]) == dotted_degree}
        if not charges:
            raise ValueError("The selected level contains no charges at this dotted degree")
    pins = dict(base_sha256=sha256(base.read_bytes()).hexdigest(),
                character_sha256=sha256((data/f"su{n}-cochains.csv.gz").read_bytes()).hexdigest())
    scratch.mkdir(parents=True, exist_ok=True)
    covered = set()
    totals = Counter()
    manifest = []
    residuals = {}
    weights = sorted({dominant(k) for k in charges})
    if weight is not None:
        if tuple(weight) not in weights:
            raise ValueError("The selected charge is not a registered dominant charge at this level")
        weights = [tuple(weight)]
    for w in weights:
        tag = "-".join(map(str,w))+".json"
        path = scratch/tag
        if path.is_file():
            record = json.loads(path.read_bytes())
            if (record["colours"], tuple(record["weight"]),record["inputs"]) != (n,w,pins):
                raise ValueError("The existing charge has different inputs")
            if "unreached_signed_index" in record and not allow_partial:
                raise ValueError("A partial charge cannot be used in a complete level")
        else:
            checkpoint = None
            if compact:
                key = sha256(json.dumps([n,w,pins],sort_keys=True).encode()).hexdigest()
                checkpoint = scratch / "lengths" / key
                checkpoint.mkdir(parents=True, exist_ok=True)
            record = column(su, base, n, w, charges[w], compact, checkpoint, allow_partial)
            record["inputs"] = pins
            temp = path.with_suffix(".writing")
            temp.write_text(json.dumps(record,separators=(",",":"))+"\n")
            temp.replace(path)
        if weight is not None:
            temp = destination.with_suffix(".writing")
            temp.write_bytes(path.read_bytes())
            temp.replace(destination)
            return
        orbit = sorted({rename_weight(w,*s) for s in PERMUTATIONS})
        if any(v in covered or charges[v] != charges[w] for v in orbit):
            raise ArithmeticError("Overlapping or unequal charge orbit")
        covered.update(orbit)
        manifest.append(dict(member=tag, orbit=orbit))
        if "unreached_signed_index" in record:
            residuals[tag] = record["unreached_signed_index"]
        rows = record["nonzero_sectors"]
        totals["registered_blocks"] += len(orbit)*len(charges[w])
        totals["nonzero"] += len(orbit)*len(rows)
        for key in ("dimension","products","translations","intersection"):
            totals[key] += len(orbit)*sum(r[key] for r in rows)
        print(n,level,w,len(covered),len(charges),sum(r["dimension"] for r in rows),flush=True)
    if covered != set(charges):
        raise ArithmeticError("Missing ordinary charge")
    scope = dict(colours=n,level=level,prime=PRIME, inputs=pins, representatives=manifest,
                 dimensions=totals, ordinary_charges=len(charges))
    if dotted_only:
        scope["charge_scope"] = "positive_dotted_degree"
    if dotted_degree is not None:
        scope["charge_scope"] = {"dotted_degree": dotted_degree}
    if residuals:
        scope["unreached_signed_indices"] = residuals
    temp = destination.with_suffix(".writing")
    with ZipFile(temp, "w") as archive:
        for item in manifest:
            save(archive,item["member"],json.loads((scratch/item["member"]).read_bytes()))
        save(archive,"level.json",scope)
    temp.replace(destination)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--colours", type=int, choices=(3,4), required=True)
    p.add_argument("--level", type=int, required=True)
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--compact", action="store_true", help="Stream integral polynomials into compressed coefficient rows")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--weight", type=int, nargs=5, help="Export the minors of one registered dominant charge as JSON")
    group.add_argument("--dotted-only", action="store_true", help="Include every charge with positive total dotted degree")
    group.add_argument("--dotted-degree", type=int, help="Include every charge at this total dotted degree")
    p.add_argument("--allow-partial", action="store_true", help="Record each unreached signed index explicitly")
    a = p.parse_args()
    solve(a.repository.resolve(), a.data, a.base, a.colours, a.level, a.scratch, a.out,
          a.compact, a.weight, a.allow_partial, a.dotted_only, a.dotted_degree)
