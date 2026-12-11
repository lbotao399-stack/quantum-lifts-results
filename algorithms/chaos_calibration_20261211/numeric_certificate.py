"""Outward-rounded complete eigensystem and ratio-interval certificates."""
from fractions import Fraction
import math
import numpy as np


def up(x):
    return math.nextafter(float(x), math.inf)


def down(x):
    return math.nextafter(float(x), -math.inf)


def add_up(a, b):
    return up(float(a) + float(b))


def mul_up(a, b):
    assert a >= 0 and b >= 0
    return up(float(a) * float(b))


def certify(a, values, vectors, require_simple=True):
    n = a.shape[0]
    assert a.shape == (n, n) and vectors.shape == (n, n)
    assert values.shape == (n,) and np.array_equal(a, a.T)
    assert np.all(np.isfinite(a)) and np.all(np.isfinite(values)) and np.all(np.isfinite(vectors))
    assert np.all(np.diff(values) >= 0)
    scalar_shift = int(round(float(np.trace(a))/n))
    centred = a-scalar_shift*np.eye(n)
    centred_values = values-scalar_shift
    assert np.array_equal(centred+scalar_shift*np.eye(n),a)
    assert np.array_equal(centred_values+scalar_shift,values)
    assert all(Fraction.from_float(float(centred[i,i]))+scalar_shift ==
               Fraction.from_float(float(a[i,i])) for i in range(n))
    assert all(Fraction.from_float(float(v))+scalar_shift == Fraction.from_float(float(w))
               for v,w in zip(centred_values,values))
    amax = float(np.max(np.abs(centred)))
    vmax = float(np.max(np.abs(vectors)))
    lmax = float(np.max(np.abs(centred_values)))
    assert max(amax, vmax, lmax) < 2.0**100
    residual_max = float(np.max(np.abs(centred @ vectors - vectors * centred_values)))
    orthogonal_max = float(np.max(np.abs(vectors.T @ vectors - np.eye(n))))
    unit_roundoff = 2.0**-53
    scale = 2 * (n + 3) * unit_roundoff
    row_l1 = mul_up(float(np.max(np.sum(np.abs(centred),axis=1))),add_up(1,4*(n+3)*unit_roundoff))
    column_l2_squared = mul_up(float(np.max(np.sum(vectors*vectors,axis=0))),add_up(1,4*(n+3)*unit_roundoff))
    residual_expression = add_up(add_up(mul_up(row_l1, vmax), mul_up(lmax, vmax)), 1)
    residual_entry_roundoff = mul_up(scale, residual_expression)
    orthogonal_expression = add_up(column_l2_squared, 1)
    orthogonal_entry_roundoff = mul_up(scale, orthogonal_expression)
    residual_bound = mul_up(n, add_up(residual_max, residual_entry_roundoff))
    defect_bound = mul_up(n, add_up(orthogonal_max, orthogonal_entry_roundoff))
    assert defect_bound < 1
    eigenvalue_error = add_up(residual_bound, mul_up(add_up(row_l1, lmax), defect_bound))
    lower = [down(v-eigenvalue_error) for v in values]
    upper = [up(v+eigenvalue_error) for v in values]
    simple = all(upper[i] < lower[i+1] for i in range(n-1))
    if require_simple:
        assert simple, "Unresolved eigenvalue ordering or degeneracy"
    return {"centering_shift":scalar_shift,"centred_matrix_row_norm_bound":row_l1,
            "column_norm_squared_bound":column_l2_squared,
            "residual_max":residual_max,"orthogonality_max":orthogonal_max,
            "residual_entry_roundoff":residual_entry_roundoff,
            "orthogonality_entry_roundoff":orthogonal_entry_roundoff,
            "residual_norm_bound":residual_bound,"orthogonality_norm_bound":defect_bound,
            "eigenvalue_error_bound":eigenvalue_error,"lower":lower,"upper":upper,
            "disjoint_intervals":simple}


def ratio_interval(certificate):
    lower, upper = certificate["lower"], certificate["upper"]
    gap_lower = [down(lower[i+1]-upper[i]) for i in range(len(lower)-1)]
    gap_upper = [up(upper[i+1]-lower[i]) for i in range(len(lower)-1)]
    assert min(gap_lower) > 0
    ratios_lower, ratios_upper = [], []
    for i in range(len(gap_lower)-1):
        ratios_lower.append(max(0., down(min(gap_lower[i:i+2])/max(gap_upper[i:i+2]))))
        ratios_upper.append(min(1., up(min(gap_upper[i:i+2])/max(gap_lower[i:i+2]))))
    lo, hi = 0., 0.
    for a,b in zip(ratios_lower,ratios_upper):
        lo, hi = down(lo+a), up(hi+b)
    count=len(ratios_lower)
    lo, hi = max(0., down(lo/count)), min(1., up(hi/count))
    assert Fraction.from_float(hi)-Fraction.from_float(lo) < Fraction(1,1000000)
    threshold=Fraction(12,25)
    decision="random" if Fraction.from_float(lo)>threshold else (
             "structured" if Fraction.from_float(hi)<threshold else "undecidable")
    return {"mean_lower":lo,"mean_upper":hi,"ratio_count":count,"decision":decision}


def common_commutant_certificate(values, vectors, first_certificate, second_matrix):
    """A certified connected coupling graph excludes a hidden common block."""
    n=len(values)
    delta=first_certificate["orthogonality_norm_bound"]
    assert delta < 0.5
    separation=min(down(first_certificate["lower"][i+1]-first_certificate["upper"][i])
                   for i in range(n-1))
    assert separation > 0
    column_residual=mul_up(math.isqrt(n)+1,add_up(first_certificate["residual_max"],
                                               first_certificate["residual_entry_roundoff"]))
    eigenvector_distance=add_up(delta,up(mul_up(4,column_residual)/separation))
    shift=int(round(float(np.trace(second_matrix))/n))
    centred=second_matrix-shift*np.eye(n)
    assert all(Fraction.from_float(float(centred[i,i]))+shift ==
               Fraction.from_float(float(second_matrix[i,i])) for i in range(n))
    norm=mul_up(float(np.max(np.sum(np.abs(centred),axis=1))),add_up(1,4*(n+3)*2.0**-53))
    bmax=float(np.max(np.abs(centred)))
    vmax=float(np.max(np.abs(vectors)))
    computed=(vectors.T@centred)@vectors
    roundoff=mul_up(2*(2*n+3)*2.0**-53,
                    add_up(mul_up(mul_up(n*n,mul_up(vmax,vmax)),bmax),1))
    vector_error=mul_up(mul_up(norm,eigenvector_distance),add_up(2,delta))
    bound=add_up(roundoff,vector_error)
    visited={0}; queue=[0]; tree=[]
    while queue:
        i=queue.pop(0)
        for j in range(n):
            if j not in visited and abs(float(computed[i,j])) > bound:
                margin=down(abs(float(computed[i,j]))-bound)
                assert margin > 0
                visited.add(j);queue.append(j);tree.append([i,j,margin])
    assert len(visited)==n,"A possible shared symmetry block was not excluded"
    return {"dimension":n,"first_spectrum_simple":True,
            "eigenvector_distance_bound":eigenvector_distance,
            "coupling_entry_error_bound":bound,"certified_spanning_tree":tree,
            "common_linear_unitary_commutant":"scalars",
            "common_antiunitary_class":"complex conjugation, square +1; unique up to scalar phase"}
