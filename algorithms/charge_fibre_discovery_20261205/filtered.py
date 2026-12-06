"""Exact native correction equations, with boundaries and free coefficients at every allowed order."""
from flint import fmpq_mat

from cochains import pivots


def sub(matrix, rows, cols):
    rows, cols = list(rows), list(cols)
    out = fmpq_mat(len(rows), len(cols))
    for i, a in enumerate(rows):
        for j, b in enumerate(cols):
            out[i,j] = matrix[a,b]
    return out


def columns(matrix, selected):
    return sub(matrix, range(matrix.nrows()), selected)


def join(left, right):
    if left.nrows() != right.nrows():
        raise ValueError("Different ambient cochains")
    out = fmpq_mat(left.nrows(), left.ncols()+right.ncols())
    for offset, matrix in ((0,left), (left.ncols(),right)):
        for i in range(out.nrows()):
            for j in range(matrix.ncols()):
                out[i,offset+j] = matrix[i,j]
    return out


def kernel(matrix):
    reduced, rank = matrix.rref()
    piv = [next(j for j in range(matrix.ncols()) if reduced[i,j]) for i in range(rank)]
    free = sorted(set(range(matrix.ncols()))-set(piv))
    out = fmpq_mat(matrix.ncols(),len(free))
    for i, col in enumerate(free):
        out[col,i] = 1
        for j, row in enumerate(piv):
            out[row,i] = -reduced[j,col]
    if matrix*out != fmpq_mat(matrix.nrows(),len(free)):
        raise ArithmeticError("Invalid homogeneous solution")
    return out


def packed(matrix):
    return {"shape":[matrix.nrows(),matrix.ncols()],
            "entries":[[i,j,str(matrix[i,j])] for i in range(matrix.nrows()) for j in range(matrix.ncols())
                       if matrix[i,j]]}


def unpacked(data):
    matrix = fmpq_mat(*data["shape"])
    for i,j,v in data["entries"]:
        matrix[i,j] = v
    return matrix


def dual(matrix):
    coords = pivots(matrix.transpose())
    if len(coords) != matrix.ncols():
        raise ArithmeticError("The chosen boundary and class representatives are dependent")
    result = fmpq_mat(matrix.ncols(), matrix.nrows())
    if coords:
        inverse = sub(matrix,coords,range(matrix.ncols())).inv()
        for i in range(inverse.nrows()):
            for j,c in enumerate(coords):
                result[i,c] = inverse[i,j]
    return result


def interval(offsets, start, stop):
    return range(offsets[start], offsets[stop])


def page_entry(maps, offsets, degree, grade, order):
    here, previous, following = offsets[degree], offsets[degree-1], offsets[degree+1]
    stop = min(len(here)-1, grade+order)
    start = max(0, grade-order+1)
    domain = interval(here,grade,stop)
    equations = sub(maps[degree], interval(following,grade,stop), domain)
    corrections = kernel(equations)
    dimension = here[grade+1]-here[grade]
    leading = sub(corrections,range(dimension),range(corrections.ncols()))
    independent = pivots(leading)
    cycles = columns(leading,independent)
    parents = interval(previous,start,grade+1)
    with_zero_lower_image = kernel(sub(maps[degree-1],interval(here,start,grade),parents))
    image = sub(maps[degree-1],interval(here,grade,grade+1),parents)*with_zero_lower_image
    boundaries = columns(image,pivots(image))
    chosen = pivots(join(boundaries,cycles))
    if len(chosen) != cycles.ncols():
        raise ArithmeticError("Incoming terms exceed the extendible cycle space")
    reps = [i-boundaries.ncols() for i in chosen if i>=boundaries.ncols()]
    basis = join(boundaries,columns(cycles,reps))
    lifts = columns(corrections,[independent[i] for i in reps])
    coordinates = dual(basis)
    return {"cycles":cycles.ncols(),"boundaries":boundaries.ncols(),
            "classes":len(reps),"class_representatives":packed(columns(cycles,reps)),
            "boundary_basis":packed(boundaries),"class_lifts":packed(lifts),
            "coupled_homogeneous":packed(corrections),"page_duals":packed(sub(
                coordinates,range(boundaries.ncols(),basis.ncols()),range(dimension)))}, (basis,coordinates,domain,lifts)


def spectral_pages(maps, offsets, last_degree, grades):
    mathematical = {}
    for degree in range(last_degree+1):
        if maps[degree+1]*maps[degree] != fmpq_mat(offsets[degree+2][-1],offsets[degree][-1]):
            raise ArithmeticError(f"Native nilpotence fails at total degree {degree}")
    receipts = []
    for order in range(1,grades+1):
        entries = []
        for degree in range(last_degree+1):
            for grade in range(grades):
                if offsets[degree][grade+1]==offsets[degree][grade]:
                    continue
                entry,chart = page_entry(maps,offsets,degree,grade,order)
                entry.update(degree=degree,grade=grade)
                mathematical[order,degree,grade] = entry,chart
                entries.append(entry)
        receipts.append({"page":order,"spaces":entries})
    for (order, degree, grade), (entry, (_, _, domain, lifts)) in mathematical.items():
        dest = mathematical.get((order,degree+1,grade+order))
        if dest is None:
            induced = fmpq_mat(0,entry["classes"])
        else:
            target, (basis,coords,_,_) = dest
            rows = interval(offsets[degree+1],grade+order,grade+order+1)
            residual = sub(maps[degree],rows,domain)*lifts
            coeff = coords*residual
            if basis*coeff != residual:
                raise ArithmeticError("Leading obstruction is outside the target cycles")
            induced = sub(coeff,range(target["boundaries"],coeff.nrows()),range(coeff.ncols()))
        entry["induced"] = packed(induced)
        entry["outgoing_rank"] = induced.rank()
        if order < grades:
            after = mathematical[order+1,degree,grade][0]
            if induced.rank() != entry["cycles"]-after["cycles"]:
                raise ArithmeticError("Induced rank and extension equations disagree")
            if dest:
                target_after = mathematical[order+1,degree+1,grade+order][0]
                if induced.rank() != target_after["boundaries"]-dest[0]["boundaries"]:
                    raise ArithmeticError("Induced rank and incoming boundary equations disagree")
    return receipts
