"""An explicit Q0 primitive for any odd scalar multitrace preserving a bilinear form."""
from collections import defaultdict
from itertools import product


def reversal_sum(trace):
    """Twice the primitive, with scalar indices 0,1,2 and fermions 3,4,5."""
    if len(trace)%2==0:
        raise ValueError("Select an odd-length trace")
    word = list(trace)
    result = defaultdict(int)
    for stop in range(len(word)-1,0,-1):
        for j in range(stop):
            x,y = word[j:j+2]
            if x!=y:
                missing = 3-x-y
                sign = 1 if y==(x+1)%3 else -1
                key = (*word[:j],3+missing,*word[j+2:])
                result[key] += sign
            word[j],word[j+1] = y,x
    if tuple(word)!=trace[::-1]:
        raise ArithmeticError("The adjacent exchanges did not reverse the trace")
    return {w:c for w,c in result.items() if c}


def primitive(word):
    i = next((i for i,tr in enumerate(word) if len(tr)%2),None)
    if i is None:
        raise ValueError("This product has no odd-length scalar trace")
    return {(word[:i]+(w,)+word[i+1:]):c for w,c in reversal_sum(word[i]).items()}


def check_free(trace):
    q = {3:((1,2),(2,1)),4:((2,0),(0,2)),5:((0,1),(1,0))}
    out = defaultdict(int)
    for raw,c in reversal_sum(trace).items():
        i, = [j for j,l in enumerate(raw) if l>=3]
        a,b = q[raw[i]]
        out[raw[:i]+a+raw[i+1:]] += c
        out[raw[:i]+b+raw[i+1:]] -= c
    out[trace] -= 1
    out[trace[::-1]] += 1
    if any(out.values()):
        raise ArithmeticError("The untraced word identity fails")


if __name__=="__main__":
    tested=0
    for n in (1,3,5,7,9):
        for word in product(range(3),repeat=n):
            check_free(word)
            tested+=1
    print(tested,"untraced word identities")
