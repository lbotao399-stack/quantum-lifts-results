"""Independent pure-odd Cartan polynomials in sorted exterior coordinates."""
from collections import Counter
from functools import lru_cache


def exterior_product(left,right):
    result=Counter()
    for first,coefficient in left.items():
        occupied=set(first)
        for second,value in right.items():
            if occupied.intersection(second):continue
            sign=(-1)**sum(i>j for i in first for j in second)
            result[tuple(sorted(first+second))]+=sign*coefficient*value
    return {key:value for key,value in result.items() if value}


class PureCartanCheck:
    def __init__(self,colours,shape):
        self.colours=colours
        self.shape=tuple(shape)
        self.letters=[(a,b,()) for a in range(shape[0]+1) for b in range(shape[1]+1) if a or b]
        self.variables=[(letter,colour) for letter in self.letters for colour in range(colours-1)]
        self.fields={}
        for j,letter in enumerate(self.letters):
            indices=[j*(colours-1)+colour for colour in range(colours-1)]
            self.fields[letter]=[{(index,):1} for index in indices]+[{(index,):-1 for index in indices}]

    @lru_cache(maxsize=4096)
    def trace(self,letters):
        total=Counter()
        for colour in range(self.colours):
            value={():1}
            for letter in letters:
                value=exterior_product(value,self.fields[letter][colour])
            total.update(value)
        return {key:value for key,value in total.items() if value}

    @lru_cache(maxsize=512)
    def word(self,word):
        value={():1}
        for trace in word:value=exterior_product(value,self.trace(trace))
        return value

    def polynomial(self,terms):
        total=Counter()
        for word,coefficient in terms:
            for key,value in self.word(word).items():
                total[key]+=coefficient*value
        return {key:value for key,value in total.items() if value}

    def monomial(self,packed,width,length):
        even,odd=packed
        if even or type(odd) is not int or odd<0 or odd>>len(self.variables):
            raise ValueError("An independent Cartan monomial has invalid pure-odd coordinates")
        indices=tuple(i for i in range(len(self.variables)) if odd & (1<<i))
        if len(indices)!=length or tuple(sum(self.variables[i][0][k] for i in indices) for k in (0,1))!=self.shape:
            raise ValueError("An independent Cartan monomial has a different charge or length")
        return indices
