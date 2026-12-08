"""Modular Gaussian elimination by exact block Schur updates on an integer rectangle."""
import numpy as np
from flint import nmod_mat


def panel_minor(values, prime, panel_width=48):
    rows, cols = values.shape
    if (panel_width < 1 or panel_width*(prime-1)**2 >= 2**53 or not np.issubdtype(values.dtype,np.integer)
            or (values.size and (values.min()<0 or values.max()>=prime))):
        raise ValueError("The input must be reduced and every block dot product exactly representable")
    matrix = values.copy(order="C")
    labels = np.arange(rows)
    columns = []
    determinant = 1
    rank = 0
    for begin in range(0,cols,panel_width):
        if rank==rows:
            break
        end = min(begin+panel_width,cols)
        active = rows-rank
        panel = matrix[rank:,begin:end].astype(np.int64)
        multipliers = np.zeros((active,end-begin),dtype=np.int64)
        swaps = []
        selected = 0
        for j in range(end-begin):
            candidates = np.flatnonzero(panel[selected:,j])
            if not len(candidates):
                continue
            pos = selected + int(candidates[0])
            if pos != selected:
                panel[[selected,pos]] = panel[[pos,selected]]
                multipliers[[selected,pos]] = multipliers[[pos,selected]]
                swaps.append((rank+selected,rank+pos))
            pivot = int(panel[selected,j])
            determinant = determinant*pivot % prime
            columns.append(begin+j)
            ratios = panel[selected+1:,j]*pow(pivot,-1,prime) % prime
            multipliers[selected,selected] = 1
            multipliers[selected+1:,selected] = ratios
            panel[selected+1:,j+1:] = (panel[selected+1:,j+1:]
                                        - ratios[:,None]*panel[selected,j+1:])%prime
            selected += 1
            if selected==active:
                break
        if selected==0:
            continue
        for i,j in swaps:
            matrix[[i,j],end:] = matrix[[j,i],end:]
            labels[[i,j]] = labels[[j,i]]
        if end<cols:
            top = rank+selected
            lower = nmod_mat(multipliers[:selected,:selected].tolist(),prime)
            inverse = np.asarray(lower.inv().tolist(),dtype=np.int64).astype(np.float64)
            upper = (inverse @ matrix[rank:top,end:].astype(np.float64)).astype(np.int64)%prime
            upper = upper.astype(np.float64)
            for start in range(top,rows,256):
                stop = min(start+256,rows)
                l = multipliers[start-rank:stop-rank,:selected].astype(np.float64)
                update = (l @ upper).astype(np.int64)
                matrix[start:stop,end:] = (matrix[start:stop,end:].astype(np.int64)-update)%prime
        rank += selected
    return labels[:rank].tolist(),columns,determinant


def controls():
    rng = np.random.default_rng(41217)
    cases = 0
    for prime in (3,251,1009,1000003):
        for m,n in ((0,3),(4,0),(1,1),(9,13),(25,17),(40,40),(51,68)):
            for inner in (0,1,5,19,67):
                a = (rng.integers(prime,size=(m,inner),dtype=np.int64)
                     @ rng.integers(prime,size=(inner,n),dtype=np.int64))%prime
                for width in (1,5,11):
                    rows,cols,det = panel_minor(a,prime,width)
                    rank = nmod_mat(a.tolist(),prime).rank() if a.size else 0
                    minor = int(nmod_mat(a[np.ix_(rows,cols)].tolist(),prime).det()) if rows else 1
                    if (rank,len(rows),minor)!=(len(rows),len(cols),det) or det==0:
                        raise ArithmeticError((prime,m,n,inner,width,rank,len(rows),minor,det))
                    cases += 1
    return cases


if __name__=="__main__":
    print(controls(),"rank and determinant comparisons")
