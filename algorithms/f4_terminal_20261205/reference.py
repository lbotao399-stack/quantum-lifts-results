"""Independent literal-word entries and forward dual-number controls."""
from itertools import combinations, permutations
import importlib.util
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('frozen_literal_albert',HERE.parent/'f4_native_checkpoint_20261204/albert_bank/generate_candidates.py')
frozen=importlib.util.module_from_spec(spec)
spec.loader.exec_module(frozen)


def literal_half_entries(base, first, pattern, side, entries, prime):
    nonzero=np.nonzero(base)
    coefficients=base[nonzero].astype(np.int64)
    first=np.asarray(first,dtype=np.int64)
    cache={():np.eye(26,dtype=np.int64)}
    def word(tokens):
        if tokens not in cache:
            assert all(len(token)==1 for token in tokens)
            cache[tokens]=word(tokens[:-1])@first[tokens[-1][0]]%prime
        return cache[tokens]
    answer=[0]*len(entries)
    for coefficient,words in frozen.half_words(pattern,side):
        matrices=[word(w) for w in words]
        for j,target in enumerate(entries):
            product=coefficients.copy()
            for axis in range(4):
                values=matrices[axis][nonzero[axis],target[axis]] if side=='left' else matrices[axis][target[axis],nonzero[axis]]
                product=product*values%prime
            answer[j]=(answer[j]+coefficient*int(product.sum()))%prime
    return answer


def forward_direction(native,candidate,halves,direction):
    """Ordinary first-order dual numbers, never reverse differentiation."""
    p=native.prime
    first=np.asarray(native.first,dtype=np.float64)
    delta=np.asarray(direction,dtype=np.float64)
    def mod(x):
        return np.remainder(x,p)
    def apply(tensor,matrix,axis):
        return mod(np.tensordot(matrix,tensor,axes=(1,axis))).transpose(tuple(range(1,axis+1))+(0,)+tuple(range(axis+1,4)))
    brackets=[]
    for i,j in combinations(range(4),2):
        brackets.append((mod(first[i]@first[j]-first[j]@first[i]),mod(delta[i]@first[j]+first[i]@delta[j]-delta[j]@first[i]-first[j]@delta[i])))
    def half(base,pattern,left):
        def action(value,derivative,matrix,dmat,axis):
            if left:
                matrix,dmat=matrix.T,dmat.T
            return apply(value,matrix,axis),mod(apply(derivative,matrix,axis)+apply(value,dmat,axis))
        end=np.zeros_like(base); dend=np.zeros_like(base)
        for pair,(i,j) in enumerate(combinations(range(4),2)):
            other=[a for a in range(4) if a not in (i,j)]
            for k,l in (other,other[::-1]):
                value,derivative=action(base,np.zeros_like(base),*brackets[pair],pattern['end'][0])
                value,derivative=action(value,derivative,first[k],delta[k],pattern['end'][1])
                value,derivative=action(value,derivative,first[l],delta[l],pattern['end'][2])
                phase=frozen.sign((i,j,k,l))
                end+=phase*value; dend+=phase*derivative
        end,dend=mod(end),mod(dend)
        answer=np.zeros_like(base); danswer=np.zeros_like(base)
        for order in permutations(range(3)):
            value,derivative=end,dend
            for axis,label in zip(pattern['middle'],order):
                value,derivative=action(value,derivative,first[label],delta[label],axis)
            phase=frozen.sign(order)
            answer+=phase*value; danswer+=phase*derivative
        return mod(answer),mod(danswer)
    left,dleft=half(native.lower,halves[candidate['left_half']],True)
    right,dright=half(native.upper,halves[candidate['right_half']],False)
    right,dright=right.transpose(candidate['join']),dright.transpose(candidate['join'])
    return int(np.sum(left*right))%p,(int(np.sum(dleft*right))+int(np.sum(left*dright)))%p
